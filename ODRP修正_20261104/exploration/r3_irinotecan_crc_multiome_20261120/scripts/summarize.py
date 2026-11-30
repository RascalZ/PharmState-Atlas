"""Build complete planned donor tables and descriptive donor-unit resampling."""
import hashlib

from common import *

A = TABLE/"A_donor_effects.csv"
B = TABLE/"B_paired_donor_effects.csv"
SUMMARY = TABLE/"donor_effect_summary.csv"
LOO = TABLE/"leave_one_donor.csv"
P005 = TABLE/"P005_exception.csv"
FINDINGS = CHECK/"direction_and_scope.json"
NOTES = ("own", "both_methods")
SEED = 208982026
NBOOT = 20000
NREG = 9
OLD_UNITS = PREVIOUS/"tables/r3_cycle_unit_pairs.csv"


def same_values(a,b):
    np.testing.assert_allclose(a,b,atol=1e-12,rtol=0,equal_nan=True)


def directions(x):
    return np.select([x.gt(0),x.lt(0),x.eq(0)],["positive","negative","zero"],default="not_estimable")


def near(x):
    return x.notna() & x.abs().lt(.01) & x.ne(0)


def summarize_A(root):
    x = read(TABLE/"A_same_nucleus_M2.csv")
    assert len(x)==18 and x.signature_id.eq(SIGID).all() and x.version.eq(REDUCED).all()
    x = x.rename(columns={"D_low":"RNA_log1p_UMI_low","D_high":"RNA_log1p_UMI_high",
                          "C_low":"ATAC_log1p_fragment_low","C_high":"ATAC_log1p_fragment_high"})
    x["n_joint_S"] = x["n_support_S"]
    x["n_joint_R"] = x["n_support_R"]
    x["joint_model_estimable"] = x.status.eq("eligible_support")
    assert x.same_ATAC_Z_M2.notna().equals(x.joint_model_estimable)
    assert x.same_RNA_M2.notna().equals(x.joint_model_estimable)
    x["RNA_direction"] = directions(x.same_RNA_M2)
    x["ATAC_direction"] = directions(x.same_ATAC_Z_M2)
    x["old_RNA_near_zero"] = near(x.old_RNA_M1)
    x["same_RNA_near_zero"] = near(x.same_RNA_M2)
    x["both_RNA_and_ATAC_positive"] = x.same_RNA_M2.gt(0)&x.same_ATAC_Z_M2.gt(0)
    x["RNA_ATAC_same_sign_nonzero"] = (
        x.same_RNA_M2.gt(0)&x.same_ATAC_Z_M2.gt(0)) | (x.same_RNA_M2.lt(0)&x.same_ATAC_Z_M2.lt(0))
    x["both_methods_evaluable"] = x.donor.map(x.groupby("donor").joint_model_estimable.all())
    x = x.merge(root[["donor","tumor_GEX_library","tumor_ATAC_library","tumor_h5_source",
                      "tumor_h5_sha256","tumor_fragments","tumor_fragment_file"]],on="donor",validate="many_to_one")
    x["motif_source"] = x.donor.map(lambda d:f"inputs/atac/{d}/motif_receipt.json")
    x["count_source"] = x.donor.map(lambda d:f"inputs/atac/{d}/count_receipt.json")
    return x


def summarize_B(root):
    n0 = read(TABLE/"B_normal_rna_M1.csv")
    u0 = read(OLD_UNITS)
    u = u0[u0.dataset_id.eq("GSE294559") & u0.signature_id.eq(SIGID)].copy()
    s0 = read(OLD_DONOR)
    s = s0[s0.dataset_id.eq("GSE294559") & s0.signature_id.eq(SIGID)].copy()
    assert len(s)==len(u)==18 and s.n_units_registered.eq(1).all() and len(n0)==36
    for short,bases in (("full","312"),("reduced","164")):
        keys = ["donor_id","method"]
        zz = s.merge(u,on=keys,validate="one_to_one",suffixes=("","_unit"))
        same_values(zz[f"effect_{bases}_own"],zz[f"{short}_effect"])
    normal = read(INPUT/"normal_case_index.csv")
    r = (n0.rename(columns={"effect":"delta_normal","unit_id":"normal_unit","status":"normal_status",
            "reason":"normal_reason","plan_id":"normal_plan_id","case_file":"normal_case_file",
            "case_sha256":"normal_case_sha256","support_source":"normal_support_source",
            "n_support_S":"normal_support_S","n_support_R":"normal_support_R","n_input":"normal_n_input"})
         .merge(root[["donor","tumor_unit","tumor_GEX_gsm","tumor_GEX_library","normal_GEX_library",
                      "normal_h5","tumor_h5_source","tumor_h5_sha256"]],on="donor",validate="many_to_one")
         .merge(normal[["donor","matrix_source","matrix_sha256"]].rename(columns={
                      "matrix_source":"normal_h5_source","matrix_sha256":"normal_h5_sha256"}),
                      on="donor",validate="many_to_one"))
    variants = []
    for v,short,count in ((VERSION,"full",312),(REDUCED,"reduced",164)):
        t = u[["unit_id","method","case_source","n_registered",*[
               f"{short}_{name}" for name in ("effect","reason","plan_id","orig_finite","orig_S","orig_R",
                                             "support_S","support_R","D_low","D_high","model_source")]]].rename(
             columns={"unit_id":"tumor_unit","case_source":"old_tumor_case","n_registered":"tumor_n_input"}) 
        t = t.rename(columns={name:"tumor_"+name.removeprefix(short+"_") for name in t if name.startswith(short+"_")})
        z = r[r.version.eq(v)].merge(t,on=["tumor_unit","method"],validate="one_to_one")
        z = z.rename(columns={"tumor_effect":"delta_tumor"})
        z["cycle_genes"] = count
        z["normal_is_estimable"] = z.delta_normal.notna()
        z["tumor_is_estimable"] = z.delta_tumor.notna()
        z["pair_is_estimable"] = z.normal_is_estimable & z.tumor_is_estimable
        reasons = z.normal_reason.fillna("")
        item = z.tumor_reason.fillna("")
        z["pair_HOLD_reason"] = np.where(z.pair_is_estimable,"",
            np.where(z.normal_is_estimable,"","normal: "+reasons)+
            np.where(z.tumor_is_estimable,"","; tumor: "+item))
        z["delta_tumor_minus_normal"] = z.delta_tumor-z.delta_normal
        z["tumor_direction"] = directions(z.delta_tumor)
        z["normal_direction"] = directions(z.delta_normal)
        z["paired_difference_direction"] = directions(z.delta_tumor_minus_normal)
        z["both_tissues_positive"] = z.delta_tumor.gt(0)&z.delta_normal.gt(0)
        z["tumor_near_zero"] = near(z.delta_tumor)
        z["normal_near_zero"] = near(z.delta_normal)
        z["pair_near_zero"] = near(z.delta_tumor_minus_normal)
        z["both_methods_evaluable"] = z.donor.map(z.groupby("donor").pair_is_estimable.all())
        variants.append(z)
    final = pd.concat(variants,ignore_index=True)
    for meas in ("delta_tumor","delta_normal","delta_tumor_minus_normal"):
        p = final.pivot(index=["donor","method"],columns="version",values=meas)
        change = ((p[VERSION]*p[REDUCED])<0).where(p.notna().all(axis=1))
        final[meas+"_flips_312_vs_164"] = [change.loc[d,m] for d,m in zip(final.donor,final.method)]
    assert len(final)==36 and final.pair_is_estimable.equals(final.delta_tumor_minus_normal.notna())
    return final


def interval(v,key,donors):
    digest = hashlib.sha256(("/".join([key,*donors])).encode("ascii")).digest()[:8]
    gen = np.random.default_rng(np.random.SeedSequence([SEED,int.from_bytes(digest,"little")]))
    draws = gen.integers(0,len(v),size=(NBOOT,len(v)))
    return np.quantile(v[draws].mean(axis=1),[.025,.975])


def contrasts(branch,x,rows,loo):
    if branch=="A":
        metrics = ("old_RNA_M1","same_RNA_M1","same_RNA_M2","same_ATAC_Z_M2",
                   "RNA_support_selection_difference","RNA_second_depth_adjustment_difference",
                   "RNA_overall_difference")
        scenarios = [(x,REDUCED,"joint_model_estimable")]
    else:
        metrics = ("delta_tumor","delta_normal","delta_tumor_minus_normal")
        scenarios = [(x[x.version.eq(v)],v,"pair_is_estimable") for v in (REDUCED,VERSION)]
    for frame,version,gate in scenarios:
        all_positions = frame.sort_values("donor")
        for stratum in NOTES:
            for method in METHODS:
                used = all_positions[all_positions.method.eq(method)]
                used = used[used[gate if stratum=="own" else "both_methods_evaluable"]]
                ids = used.donor.tolist()
                n = len(ids)
                for metric in metrics:
                    y = used[metric].to_numpy(dtype=float)
                    assert np.isfinite(y).all()
                    label = {"branch":branch,"version":version,"method":method,"donor_scope":stratum,"metric":metric}
                    row = label | {"unit":"chromVAR Z" if metric=="same_ATAC_Z_M2" else "mean log1p(CP10k)",
                          "registered":NREG,"n":n,"donors":"|".join(ids),
                          "positive":int(sum(y>0)),"negative":int(sum(y<0)),"zero":int(sum(y==0)),
                          "mean":np.mean(y) if n else None,"median":np.median(y) if n else None,
                          "min":np.min(y) if n else None,"max":np.max(y) if n else None,
                          "bootstrap_reps":NBOOT if n>=6 else 0}
                    if n>=6:
                        row["CI95_low"],row["CI95_high"] = interval(y,branch+"/"+version+"/"+stratum,ids)
                    else:
                        row["CI95_low"],row["CI95_high"] = None,None
                    if n>=3:
                        lm = (y.sum()-y)/(n-1)
                        row |= {"LOO_min":lm.min(),"LOO_max":lm.max(),
                                "largest_influence_donor":ids[np.argmax(np.abs(lm-y.mean()))],
                                "LOO_min_donor":ids[lm.argmin()],"LOO_max_donor":ids[lm.argmax()]}
                        for d,v in zip(ids,lm):
                            loo.append(label|{"omitted_donor":d,"n_original":n,"n_remaining":n-1,
                                              "mean_without_donor":v,"mean_change_from_all":v-y.mean()})
                    else:
                        row |= dict.fromkeys(("LOO_min","LOO_max","largest_influence_donor","LOO_min_donor","LOO_max_donor"))
                    rows.append(row)


def findings(a,b,summary):
    sr = summary[summary.donor_scope.eq("both_methods")].set_index(["branch","version","method","metric"])
    n = a.loc[a.both_methods_evaluable,"donor"].nunique()
    checks = {}
    for m in METHODS:
        z,r = (sr.loc["A",REDUCED,m,k] for k in ("same_ATAC_Z_M2","same_RNA_M2"))
        assert int(z.n)==int(r.n)==n
        checks[m] = {"ATAC_mean_positive":bool(z["mean"]>0),"ATAC_strict_majority_positive":bool(z.positive>n/2),
                     "ATAC_leave_one_out_all_positive":bool(z.LOO_min>0),
                     "same_RNA_mean_positive":bool(r["mean"]>0),"same_RNA_strict_majority_positive":bool(r.positive>n/2)}
    decision = ("HOLD_INSUFFICIENT_COMMON_DONORS" if n<6 else
                "DIRECTION_SUPPORTED_IN_CRC" if all(all(z.values()) for z in checks.values()) else
                "NO_CONSISTENT_ATAC_DIRECTION")
    ab = {}
    for m in METHODS:
        aa = a[a.method.eq(m)]
        bb = b[b.method.eq(m)&b.version.eq(REDUCED)]
        ab[m] = {"n_A_estimated":int(aa.joint_model_estimable.sum()),"n_A_ATAC_positive":int(aa.same_ATAC_Z_M2.gt(0).sum()),
                 "n_A_ATAC_and_RNA_positive":int(aa.both_RNA_and_ATAC_positive.sum()),
                 "n_A_two_positive_on_common_eligible_donors":int(aa.loc[aa.both_methods_evaluable,"both_RNA_and_ATAC_positive"].sum()),
                 "n_B_paired":int(bb.pair_is_estimable.sum()),
                 "n_B_normal_positive_paired":int(bb.loc[bb.pair_is_estimable,"delta_normal"].gt(0).sum()),
                 "n_B_both_positive":int(bb.both_tissues_positive.sum()),
                 "n_B_tumor_bigger":int(bb.delta_tumor_minus_normal.gt(0).sum())}
    return {"A_conclusion":decision,"A_n_common":n,"A_common_checks":checks,
            "A_n_joint_RNA_and_ATAC_positive_both_methods":int(a.groupby("donor").both_RNA_and_ATAC_positive.all().sum()),
            "B_n_common":b.loc[b.version.eq(REDUCED)&b.both_methods_evaluable,"donor"].nunique(),
            "B_n_joint_positive_both_tissues_both_methods":int(b[b.version.eq(REDUCED)].groupby("donor").both_tissues_positive.all().sum()),
            "method_counts":ab,"registered_donors":9,"bootstrap_repetitions_when_n_ge_6":NBOOT,
            "historical_global_gate":"0/24 and 0/9 unchanged",
            "checked_beijing":now()}


def main():
    frozen()
    m = ordered_roster()
    a,b = summarize_A(m),summarize_B(m)
    write(A,a)
    write(B,b)
    cols = ["branch","version","method","donor_scope","metric","omitted_donor","n_original",
            "n_remaining","mean_without_donor","mean_change_from_all"]
    rows,loo = [],[]
    contrasts("A",a,rows,loo)
    contrasts("B",b,rows,loo)
    s = pd.DataFrame(rows)
    write(SUMMARY,s)
    write(LOO,pd.DataFrame(loo,columns=cols))
    pa = a[a.donor.eq("P005")][["donor","method","version","old_RNA_M1","same_RNA_M2","same_ATAC_Z_M2","status","reason"]].assign(branch="A")
    pb = b[b.donor.eq("P005")][["donor","method","version","delta_tumor","delta_normal","delta_tumor_minus_normal","pair_is_estimable","pair_HOLD_reason"]].assign(branch="B")
    write(P005,pd.concat([pa,pb],ignore_index=True))
    log = findings(a,b,s)
    save(FINDINGS,log)
    print("MULTIOME_DONORS",log["A_conclusion"],"common",log["A_n_common"],log["B_n_common"],
          log["method_counts"],flush=True)


if __name__=="__main__":
    main()
