"""Verify paired, matched-background, figure, manuscript and query values."""
import re
import sqlite3

from common import *
from summarize_pairs import UNITS,DONORS,SUMMARY,LOO,FLAGGED
from evaluate_controls import DONOR as BGD,DRAW as BGR,SUMMARY as BGS,LOO as BGL,OBSERVED
from match_controls import GROUPS,POOL,PROFILE,RECEIPT
from build_database import DB,QUERY_COUNTS
from write_manuscript import relocate,after,before,OLD,results_r3
from qualify_crc import h5py


def check_pairs(u,d,s):
    qa = load(CHECK/"six_study_pairing.json")
    assert qa["status"]=="PASS"
    check_attestation(qa["input"]+qa["output"])
    z = load(CHECK/"old_312_replay.json")
    assert z["status"]=="PASS" and z["estimable"]==182 and z["indices_and_spline_exact"]
    assert z["n_rows"]==378 and z["max_abs_error"]<1e-12
    labels = read(CHECK/"source_label_audit.csv")
    assert labels.status.value_counts().to_dict()=={"PASS":57,"HOLD":26}
    historical = u[u.dataset_id.isin(REPLAY)]
    assert len(historical)==378 and historical.reduced_effect.count()==182
    assert (historical.full_effect.isna()==historical.reduced_effect.isna()).all()
    missing = historical[historical.case_source.isna()]
    assert len(missing)==26*6 and missing.pair_reason.str.contains("fewer_than400_registered_cells").all()
    assert len(u)==498 and len(d)==252 and len(s)==36 and qa["donor_paired"]==215
    usable = u[u.pair_status.eq("PAIRED")]
    assert len(usable)==287 and usable.support_relation.eq("identical").all()
    for a in ("S","R"):
        e = usable[f"paired_{a}"]
        assert (e>=100).all() and e.eq(usable[f"full_support_{a}"]).all() and e.eq(usable[f"reduced_support_{a}"]).all()
    for side,x,y in (("312","paired_full","full_effect"),("164","paired_reduced","reduced_effect")):
        assert usable[x].eq(usable[y]).all()
        a = usable.groupby(DKEY)[x].mean().sort_index()
        t = d[d.paired_status.eq("PAIRED")].set_index(DKEY).sort_index()
        assert t.index.equals(a.index)
        np.testing.assert_allclose(t[f"effect_{side}_paired"],a,atol=1e-12,rtol=0)
    flips = d[d.version_flip].set_index(DKEY)
    assert len(flips)==3
    assert set(flips.index.get_level_values("donor_id"))=={CRC+"::P005",HCMI+"::HCM-CSHL-0073-C25"}
    assert flips.near_zero_312_nonzero.all() and flips.near_zero_164_nonzero.all()
    assert s.loc[("GSE185214","sig-21304"),"paired"].eq(0).all()
    sig = s.xs("sig-20898",level="signature_id")
    assert len(sig)==12 and sig.paired.ge(3).all() and sig.mean_164_paired.gt(0).all() and sig.mean_312_paired.gt(0).all()
    loo = read(LOO)
    for key,a in d.groupby(SKEY):
        row = s.loc[key]
        f = a[a.paired_status.eq("PAIRED")]
        assert len(f)==row.paired and len(a)==row.registered
        v = loo[(loo.dataset_id==key[0])&(loo.signature_id==key[1])&(loo.method==key[2])]
        if len(f)<3:
            assert v.empty
            continue
        assert len(v)==len(f)
        reduced = f.set_index("donor_id").effect_164_paired
        vals = [(reduced.sum()-reduced.loc[x])/(len(f)-1) for x in v.omitted_donor]
        np.testing.assert_allclose(v.mean_164,vals,atol=1e-12,rtol=0)
    return {"unit_positions":len(u),"paired_units":len(usable),"donor_positions":len(d),
            "paired_donors":len(d[d.paired_status.eq("PAIRED")]),"leave_one_rows":len(loo)}


def check_background(d,b):
    m = load(RECEIPT)
    for f,key in ((GROUPS,"sets_sha256"),(POOL,"pool_sha256"),(PROFILE,"profiles_sha256")):
        assert sha(f)==m[key]
    if m["status"]!="PASS":
        assert b.n_valid.eq(0).all()
        return {"status":m["status"],"reference_sets":0}
    check_attestation(load(CHECK/"background_replay.json")["sources"])
    assert m["accepted"]==199 and all(x["passed"] for x in m["qc"])
    targets = gene_sets()[1]
    profile = read(POOL).set_index("gene",verify_integrity=True)
    members = read(TABLE/"background_gene_members.csv")
    assert len(members)==199*164
    for group in load(GROUPS):
        names = group["genes"]
        a = members[members.draw_id.eq(group["draw_id"])].sort_values("position")
        assert a.target_gene.tolist()==targets and a.reference_gene.tolist()==names and len(set(names))==164
        assert profile.loc[names,"candidate_pool"].all()
        assert np.array_equal(profile.loc[names,"cohort_detected"],profile.loc[targets,"cohort_detected"])
    stats = read(BGD)
    draws = read(BGR)
    observed = read(OBSERVED)
    loo = read(BGL)
    assert len(stats)==10746 and len(draws)==1194 and len(observed)==54 and len(loo)==54
    assert not stats.duplicated(DKEY+["draw_id"]).any()
    crc = d.loc[d.dataset_id.eq(CRC)].set_index(DKEY,verify_integrity=True)
    joined = crc.loc[pd.MultiIndex.from_frame(observed[DKEY])]
    np.testing.assert_allclose(joined.effect_164_paired,observed.from_native_counts,atol=1e-12,rtol=0)
    for a in ("S","R"):
        np.testing.assert_array_equal(crc.loc[pd.MultiIndex.from_frame(stats[DKEY]),f"paired_{a}"],stats[f"n_support_{a}"])
    positive = {}
    for (s,m),g in stats.groupby(["signature_id","method"]):
        z = b.loc[CRC,s,m]
        p = g.pivot(index="draw_id",columns="donor_id",values="effect")
        assert len(p.columns)==9
        full = p.dropna()
        oriented = full.mean(axis=1)*z.expected
        a = draws[draws.signature_id.eq(s)&draws.method.eq(m)].set_index("draw_id")
        np.testing.assert_allclose(a.loc[full.index,"oriented_mean"],oriented,atol=1e-12,rtol=0)
        np.testing.assert_allclose([z.background_min_oriented,z.background_median_oriented,z.background_max_oriented],
            [oriented.min(),oriented.median(),oriented.max()],atol=1e-12,rtol=0)
        assert int((oriented>=z.actual_oriented-1e-12).sum())==z.n_reaches_actual==0 and z.n_valid==len(full)==199
        positive[s+"_"+m] = int(oriented.gt(0).sum())
    audit = read(CHECK/"P001_BG001_independent.csv")
    assert len(audit)==6 and audit.absolute_error.max()<1e-12
    return {"status":"PASS","reference_sets":199,"donor_effects":len(stats),"study_effects":len(draws),
            "positive_reference_means_in_expected_direction":positive,"native_effect_checks":len(observed),
            "first_set_P001_checks":len(audit)}


def check_documents(d,s,b):
    results = (PAPER/"Results.md").read_text(encoding="utf-8")
    base = relocate((OLD/"Results.md").read_text(encoding="utf-8"))
    assert before(results,"## R3 ")==before(base,"## R3 ")
    assert before(after(results,"## R3 "),"## R4 ")==results_r3(d,s,b)
    assert after(results,"## R4 ").startswith(after(base,"## R4 "))
    cov = read(TABLE/"crc_fixed_r4_gene_coverage.csv")
    apo = cov[cov.program.eq("apoptosis")]
    assert len(apo)==9 and apo.required.eq(159).all() and apo.matched.eq(158).all()
    assert apo.missing.eq("GPX1").all() and not apo.GPX1_stable_id_present.any()
    for name,n in (("EMT",194),("hypoxia",190)):
        prog = cov[cov.program.eq(name)]
        assert len(prog)==9 and prog.required.eq(n).all() and prog.matched.eq(n).all()
    docs = [TASK/"README.md",TASK/"结果与文章安排.md",TASK/"queries/README.md",
            *(PAPER/n for n in ("Results.md","Methods.md","Discussion.md","图注.md"))]
    n = 0
    for f in docs:
        for u in re.findall(r"\]\(([^)]+)\)",f.read_text(encoding="utf-8")):
            if u.startswith(("https://","http://","#")):
                continue
            p = (f.parent/u.partition("#")[0]).resolve()
            if p!=(CHECK/"final_qa.json").resolve():
                assert p.exists(),(f.name,u)
            n += 1
    return docs,n


def main():
    frozen()
    u,d,s = [read(p) for p in (UNITS,DONORS,SUMMARY)]
    s = s.set_index(SKEY,verify_integrity=True)
    b = read(BGS).set_index(SKEY,verify_integrity=True)
    pair = check_pairs(u,d,s)
    bg = check_background(d,b)
    docs,links = check_documents(d,s,b)
    db = load(CHECK/"database_receipt.json")
    assert db["status"]=="PASS" and db["query_rows"]==QUERY_COUNTS and sha(DB)==db["database_sha256"]
    trace = load(CHECK/"reader_to_support.json")
    assert len(trace)==2 and trace[0]["dataset_id"]==PDAC and trace[1]["dataset_id"]==CRC
    if bg["status"]=="PASS":
        assert abs(trace[1]["BG001"]-trace[1]["BG001_refit"])<1e-12
    fig = load(CHECK/"figure_sources.json")
    check_attestation(fig["inputs"]+fig["outputs"])
    assert fig["shown_study_method_signature_rows"]==len(s) and fig["background_positions"]==len(b)
    scans = sorted((TASK/"scripts").glob("*.py"))+sorted((TASK/"scripts").glob("*.R"))
    files = docs+scans+[TASK/"run.ps1",DB,UNITS,DONORS,SUMMARY,LOO,FLAGGED,BGD,BGR,BGS,BGL]
    files += [PROJECT/q["path"] for q in fig["outputs"]]
    files.extend(sorted((TASK/"queries").glob("*.sql"))+sorted((TASK/"queries").glob("*.csv")))
    save(CHECK/"final_qa.json",{"status":"PASS","checked_beijing":now(),"pairing":pair,"background":bg,
        "reader_queries":db["query_rows"],"reader_traces_proven":len(trace),"local_document_links":links,
        "CRC_complete_159_eligible_donors":0,"old_R1_R2_R4_source_text_checked":True,
        "software":{"python":sys.version.split()[0],"numpy":np.__version__,"pandas":pd.__version__,
                    "h5py":h5py.__version__,"sqlite":sqlite3.sqlite_version,
                    "R":load(CHECK/"old_312_replay.json")["R"],"matplotlib":fig["matplotlib"]},
        "scientific_status":"HOLD_FOR_SCIENTIFIC_VALIDATION; exploratory author draft",
        "files":attestation(files)})
    event("delivery_verification","complete","Matched and paired numerical evidence, all query results, captions and author draft verified")
    print("DELIVERY_VERIFIED",pair,bg["status"],db["query_rows"])


if __name__=="__main__":
    main()
