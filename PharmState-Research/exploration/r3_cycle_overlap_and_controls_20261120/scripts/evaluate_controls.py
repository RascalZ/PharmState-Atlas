"""Evaluate matched CRC programs on exactly the archived 164 M1 support."""
import subprocess

from common import *
from match_controls import crc_units, read_native, normalize, GROUPS, RECEIPT
from summarize_pairs import UNITS, DONORS
from scipy import sparse

DONOR = TABLE/"crc_background_donor_effects.csv"
DRAW = TABLE/"crc_background_draw_effects.csv"
SUMMARY = TABLE/"crc_background_summary.csv"
LOO = TABLE/"crc_background_loo.csv"
OBSERVED = CHECK/"crc_observed_164_replay.csv"

DONOR_COLUMNS = DKEY+["draw_id","unit_id","effect","n_support_S","n_support_R","status","reason","support_source"]
DRAW_COLUMNS = SKEY+["draw_id","mean_signed","oriented_mean","n_donors","status","reason",
                     "n_donors_expected","reaches_observed"]
LOO_COLUMNS = SKEY+["omitted_donor","remaining_donors","actual_signed","actual_oriented","background_median_oriented",
                    "background_min_oriented","background_max_oriented","reaches_actual","n_valid"]


def read_case(u):
    record = read(CRC_SCORED).set_index("unit_id").loc[u.unit_id]
    p = SNAPSHOT/record.case_file
    assert sha(p)==record.case_sha256
    case = read(p)
    assert case.cell_id.is_unique and len(case)==u.nuclei_positive_RNA
    return p,case


def gene_matrix(genes,sets):
    index = {g:i for i,g in enumerate(genes)}
    positions = np.array([[index[g] for g in subset] for subset in sets])
    n_groups,n_each = positions.shape
    anchor = np.unique(positions)
    cols = np.searchsorted(anchor,positions).ravel()
    row_ptr = np.arange(n_groups+1)*n_each
    W = sparse.csr_matrix((np.full(len(cols),1/n_each),cols,row_ptr),shape=(n_groups,len(anchor)))
    return W,anchor,positions


def run_unit(u,sets,effects,expected):
    x,genes,tags,depths,_ = read_native(u)
    original,case = read_case(u)
    tags = [u.rna_barcode_namespace+"::"+tag for tag in tags]
    assert tags==case.cell_id.tolist() and np.array_equal(depths,case.n_counts.to_numpy())
    m,features,positions = gene_matrix(genes,sets)
    direct = None
    if u.candidate=="P001":
        matrix = x[positions[1],:].toarray()
        direct = np.log1p(matrix*(10000/depths)[None,:]).mean(axis=0)
    small = normalize(x[features,:].tocsc(),depths)
    Z = (m @ small).toarray()
    del x,small
    raw_y = case[f"cycle_program__{REDUCED}"]
    max_y_delta = float(np.max(abs(Z[0]-raw_y)))
    assert max_y_delta<1e-12
    if direct is not None:
        np.testing.assert_allclose(direct,Z[1],atol=1e-12,rtol=0)
    stored = read(TASK/"support"/(u.unit_id+".csv.gz"))
    stored = stored[stored.scope.eq("original_164")]
    assert len(effects)==6 and effects.reduced_effect.notna().all()
    reports,beta_checks,audit = [],[],[]
    for k in effects.itertuples(index=False):
        e = expected.loc[k.donor_id,k.signature_id,k.method]
        g = stored[stored.signature_id.eq(k.signature_id)&stored.method.eq(k.method)]
        ix = g.row_index.to_numpy(dtype=int)-1
        assert len(ix)==len(set(ix))==len(g)
        assert case.cell_id.iloc[ix].tolist()==g.cell_id.tolist()
        np.testing.assert_allclose(case.D.iloc[ix],g.D,atol=1e-12,rtol=0)
        S = g.G.eq(1).to_numpy()
        R0 = g.G.eq(0).to_numpy()
        assert (S|R0).all()
        lab = case[f"{k.signature_id}__{k.method}__label"].iloc[ix]
        assert np.array_equal(S,lab.eq("pred_S")) and np.array_equal(R0,lab.eq("pred_R"))
        assert int(S.sum())==k.reduced_support_S==e.own_n_S and int(R0.sum())==k.reduced_support_R==e.own_n_R
        w = g.beta_weight.to_numpy()
        beta = Z[:,ix] @ w
        assert abs(beta[0]-e.own_effect)<1e-12 and abs(beta[0]-k.reduced_effect)<1e-12
        identity = {"dataset_id":CRC,"donor_id":u.donor_id,"signature_id":k.signature_id,
                    "method":k.method}
        support = {"unit_id":u.unit_id,"n_support_S":int(S.sum()),"n_support_R":int(R0.sum()),
                   "support_source":k.support_source}
        beta_checks.append(identity|support|{
            "archived_164":e.own_effect,"from_native_counts":beta[0],
            "absolute_beta_error":abs(e.own_effect-beta[0]),"max_nucleus_program_error":max_y_delta,
            "count_source":u.matrix_source,"count_sha256":u.matrix_sha256,"case_source":loc(original)})
        valid = (np.isfinite(Z[:,ix]).all(axis=1)&(Z[:,ix[S]].var(axis=1,ddof=1)>1e-12)&
                 (Z[:,ix[R0]].var(axis=1,ddof=1)>1e-12))
        assert valid[0]
        for j,(b,ok) in enumerate(zip(beta[1:],valid[1:]),1):
            reports.append(identity|support|{"draw_id":f"BG{j:03d}","effect":b if ok else None,
                          "status":"ESTIMABLE" if ok else "HOLD",
                          "reason":"" if ok else "nonfinite_or_degenerate_group_outcome_on_locked_support"})
        if direct is not None:
            assert valid[1]
            audit.append(pd.DataFrame({"signature_id":k.signature_id,"method":k.method,
                "cell_id":[tags[i] for i in ix],"D":case.D.iloc[ix].to_numpy(),
                "G":S.astype(int),"Y_from_counts":direct[ix],"stored_weighted_effect":beta[1]}))
    if audit:
        write(INPUT/"audit_P001_BG001_ready.csv",pd.concat(audit,ignore_index=True))
    print("CRC_FIXED_SUPPORT",u.unit_id,len(case),len(reports),"background effects",flush=True)
    return reports,beta_checks


def describe_effects(don_stats,observed,cfg,drawcfg):
    background = []
    sums = []
    leave_out = []
    for key,a in observed.groupby(SKEY,sort=True):
        scope = dict(zip(SKEY,key))
        e = int(cfg["signatures"][key[1]]["expected"])
        assert len(a)==9 and a.donor_id.is_unique and a.from_native_counts.notna().all()
        true = a.set_index("donor_id").from_native_counts
        mask = don_stats.signature_id.eq(key[1])&don_stats.method.eq(key[2])
        compare = don_stats[mask].pivot(index="draw_id",columns="donor_id",values="effect").reindex(columns=true.index)
        assert len(compare)==drawcfg["planned_groups"] and len(compare.columns)==len(true)
        valid = compare.notna().all(axis=1)
        avalid = compare[valid]
        actual_signed = true.mean()
        directed = actual_signed*e
        tol = cfg["paired"]["tol"]
        signed = compare.mean(axis=1).where(valid)
        comparison = (signed*e).ge(directed-tol)
        for draw in compare.index:
            n_ok = int(compare.loc[draw].count())
            background.append(scope|{"draw_id":draw,"mean_signed":signed.loc[draw],
                "oriented_mean":signed.loc[draw]*e,"n_donors":n_ok,
                "status":"ESTIMABLE" if valid.loc[draw] else "HOLD",
                "reason":"" if valid.loc[draw] else "requires all nine original support fits",
                "n_donors_expected":int(np.sign(compare.loc[draw]).eq(e).sum()) if valid.loc[draw] else None,
                "reaches_observed":bool(comparison.loc[draw]) if valid.loc[draw] else None})
        loo = []
        for omit in true.index:
            m = true.drop(omit).mean()
            o = e*avalid.drop(columns=omit).mean(axis=1)
            loo.append(scope|{"omitted_donor":omit,"remaining_donors":8,"actual_signed":m,"actual_oriented":m*e,
                             "background_median_oriented":o.median(),"background_min_oriented":o.min(),
                             "background_max_oriented":o.max(),"reaches_actual":int(o.ge(m*e-tol).sum()),
                             "n_valid":len(avalid)})
        leave_out.extend(loo)
        empirical = signed[valid]*e
        sums.append(scope|{
            "expected":e,"status":"ESTIMABLE" if len(empirical) else "HOLD_NO_VALID_REFERENCE",
            "reason":"" if len(empirical) else "No background set estimable on all nine original supports",
            "n_donors_actual":len(true),"n_planned":drawcfg["planned_groups"],"n_matched":len(compare),
            "n_valid":int(valid.sum()),"n_excluded":int((~valid).sum()),
            "n_reaches_actual":int(comparison.sum()),"actual_signed":actual_signed,"actual_oriented":directed,
            "actual_n_donors_expected":int(np.sign(true).eq(e).sum()),
            "actual_n_donors_opposite":int(np.sign(true).eq(-e).sum()),
            "background_median_signed":signed[valid].median(),
            "background_median_oriented":empirical.median(),
            "background_min_oriented":empirical.min(),"background_max_oriented":empirical.max(),
            "background_p025_oriented":empirical.quantile(.025),"background_p975_oriented":empirical.quantile(.975),
            "loo_actual_signed_min":min(z["actual_signed"] for z in loo),
            "loo_actual_signed_max":max(z["actual_signed"] for z in loo),
            "loo_actual_oriented_min":min(z["actual_oriented"] for z in loo),
            "loo_actual_oriented_max":max(z["actual_oriented"] for z in loo),
            "loo_reaches_min":min(z["reaches_actual"] for z in loo) if len(empirical) else None,
            "loo_reaches_max":max(z["reaches_actual"] for z in loo) if len(empirical) else None,
        })
    return background,sums,leave_out


def hold(cfg,receipt):
    summary = []
    donor = read(DONORS)
    for (s,m),g in donor[donor.dataset_id.eq(CRC)].groupby(["signature_id","method"]):
        f = g.effect_164_own
        summary.append({"dataset_id":CRC,"signature_id":s,"method":m,"status":receipt["status"],
                        "expected":int(g.expected.iloc[0]),"reason":"Background matching failed frozen quantity or balance checks",
                        "n_donors_actual":int(f.count()),"actual_signed":f.mean(),"actual_oriented":f.mean()*int(g.expected.iloc[0]),
                        "n_planned":cfg["planned_groups"],"n_matched":receipt["accepted"],"n_valid":0,
                        "n_excluded":receipt["accepted"],"n_reaches_actual":None})
    for p,col in ((DONOR,DONOR_COLUMNS),(DRAW,DRAW_COLUMNS),(LOO,LOO_COLUMNS)):
        write(p,pd.DataFrame(columns=col))
    write(SUMMARY,summary)
    save(CHECK/"background_replay.json",{"status":receipt["status"],"n_actual_count_replays":0,
                                       "background_comparison_unavailable":True,"time_beijing":now()})
    event("background_results","HOLD",receipt["status"])


def main():
    plan = frozen()
    cfg = plan["background"]
    r = load(RECEIPT)
    assert r["protocol_sha256"]==sha(PROTOCOL) and r["sets_sha256"]==sha(GROUPS)
    assert r["no_SR_or_model_effect_used"]
    if r["status"]!="PASS":
        hold(cfg,r)
        print("CRC_BACKGROUND",r["status"])
        return
    draws = load(GROUPS)
    full,target,_,union,_ = gene_sets()
    forbidden = set(full)|union
    assert len(draws)==cfg["planned_groups"] and len({tuple(sorted(z["genes"])) for z in draws})==len(draws)
    assert all(len(z["genes"])==len(set(z["genes"]))==len(target) and not forbidden.intersection(z["genes"]) for z in draws)
    units = read(UNITS)
    accepted = read(ARCHIVE_DONORS)
    accepted = accepted[accepted.dataset_id.eq(CRC)&accepted.version.eq(REDUCED)].set_index(
        ["donor_id","signature_id","method"],verify_integrity=True)
    groups = [target,*[z["genes"] for z in draws]]
    dat,checks = [],[]
    event("background_fit","start","Reconstruct original CRC programme values and apply outcome-only reference substitutions on fixed support")
    for u in crc_units().itertuples(index=False):
        results,audit = run_unit(u,groups,units[units.unit_id.eq(u.unit_id)],accepted)
        dat.extend(results)
        checks.extend(audit)
    x,y = pd.DataFrame(dat),pd.DataFrame(checks)
    assert len(x)==9*6*cfg["planned_groups"] and len(y)==54
    bg,s,l = describe_effects(x,y,plan,cfg)
    for path,rows in ((DONOR,x),(OBSERVED,y),(DRAW,bg),(SUMMARY,s),(LOO,l)):
        write(path,rows)
    robin = subprocess.run([str(R),"--vanilla","scripts/audit_P001.R"],cwd=TASK,
                           capture_output=True,text=True,encoding="utf-8",check=True)
    (CHECK/"P001_BG001_independent.log").write_text(robin.stdout,encoding="utf-8")
    aa = read(CHECK/"P001_BG001_independent.csv")
    assert len(aa)==6 and (aa.absolute_error<1e-12).all()
    save(CHECK/"background_replay.json",{"status":"PASS","time_beijing":now(),"n_actual_count_replays":len(y),
        "native_program_max_abs_error":float(y.max_nucleus_program_error.max()),
        "actual_beta_max_abs_error":float(y.absolute_beta_error.max()),
        "independent_BG001_P001_checks":len(aa),
        "BG001_P001_max_abs_error":float(aa.absolute_error.max()),
        "numerical_method":"coefficient by residualized G weights on fixed spline design, audited by ordinary R lm",
        "sources":attestation([RECEIPT,GROUPS,OBSERVED,DONOR,DRAW,SUMMARY,LOO,CHECK/"P001_BG001_independent.csv"])})
    event("background_results","complete","Actual 164 effects reconciled to native RNA; first matched group repeated independently for donor P001",
          ("statistical-analysis",))
    print("CRC_BACKGROUND_PASS",len(x),"donor effects,",len(bg),"draws-by-comparison",flush=True)


if __name__=="__main__":
    main()
