from common import *
from scipy.stats import beta
import argparse

pa=argparse.ArgumentParser()
pa.add_argument("mode",choices=["real","controls"])
args=pa.parse_args()
mode=args.mode
root=TASK/"inputs"/"matched_reference"
cfg=jread(TASK/"ox_matched_reference_freeze.json")
prior=read(COLOW/"results/event_data.csv")
prior=prior[prior.variant.eq("fixed_full")&prior.event.eq("joint_low")]
f=TABLE/"matched_reference_real_donors.csv"
assert f.exists()
real=read(f)
keys=["dataset_id","unit_id","donor_id","method"]
assert len(real)==len(prior)==32 and not real.duplicated(keys).any()
m=real.merge(prior,on=keys,how="outer",validate="one_to_one",suffixes=("","_prior"),indicator=True)
a=m.comparison_status.eq("ESTIMABLE_ACTUAL")
b=m.status.isin(["eligible","HOLD_conditional"])
conditional_only=m.status.eq("HOLD_conditional")
assert m.loc[conditional_only,"reason_prior"].eq("binary_event_zero_variance_in_group").all()
assert m.loc[conditional_only,["n_event_S_prior","n_event_R_prior","raw_S_minus_R"]].notna().all(axis=None)
v=m.assign(same_eligible=a.eq(b),
           same_n_S=m.n_support_S.eq(m.n_S)|(~a&m.n_support_S.isna()&m.n_S.isna()),
           same_n_R=m.n_support_R.eq(m.n_R)|(~a&m.n_support_R.isna()&m.n_R.isna()),
           same_events_S=(~a)&m.n_event_S.isna()&m.n_event_S_prior.isna()|(a&m.n_event_S.eq(m.n_event_S_prior)),
           same_events_R=(~a)&m.n_event_R.isna()&m.n_event_R_prior.isna()|(a&m.n_event_R.eq(m.n_event_R_prior)))
v["abs_gap_delta_pp"]=v.gap_pp.sub(100*v.raw_S_minus_R).abs()
v["validated"]=v["_merge"].eq("both")&v.same_eligible&v.same_n_S&v.same_n_R&v.same_events_S&v.same_events_R&(~a|v.abs_gap_delta_pp.lt(1e-10))
write("matched_real_replay_check.csv",v)
if not v.validated.all():
    jwrite(CHECK/"matched_real_replay.json",{"status":"HOLD_real_endpoint_discrepancy","bad_rows":int((~v.validated).sum())})
    print(v.loc[~v.validated,keys+["same_eligible","same_n_S","same_n_R","same_events_S","same_events_R","abs_gap_delta_pp"]].to_string(index=False))
    raise SystemExit(2)
inputs=[root/u/"real_score_receipt.json" for u in real.unit_id.unique()]
assert all(jread(p)["status"]=="PASS" for p in inputs)
jwrite(CHECK/"matched_real_replay.json",{
 "utc":now(),"status":"PASS_REAL_REPLAY","replayed_rows":len(v),"n_estimable":int(a.sum()),
 "n_old_joint_support_hold_preserved":int((~a).sum()),
 "n_old_conditional_hold_with_valid_observed_rate":int(conditional_only.sum()),
 "max_abs_gap_delta_pp":float(v.abs_gap_delta_pp.max()),
 "prior_events_sha256":sha(COLOW/"results/event_data.csv"),
 "verified_u_and_bcs_scores_and_labels":all(all(i["same_labels"] and i["same_finite_axis"] for i in jread(p)["real_score_replay"]) for p in inputs),
 "real_outputs_sha256":sha(f),
})
if mode=="real":
    print("REAL REPLAY PASS",len(v),"rows",int(a.sum()),"estimable",flush=True)
    raise SystemExit(0)

contr=read(TABLE/"matched_reference_controls_donors.csv")
B=cfg["B"]
assert len(contr)==B*32 and contr.control_id.nunique()==B and not contr.duplicated(["control_id"]+keys).any()
assert contr.groupby("control_id").size().eq(32).all()
t=contr.merge(real[keys+["gap_pp","n_support_S","n_support_R","n_event_S","n_event_R","comparison_status"]],on=keys,
              how="left",validate="many_to_one",suffixes=("_reference","_real"))
t["paired"]=t.gap_pp_reference.notna()&t.gap_pp_real.notna()
t["reference_minus_real_pp"]=t.gap_pp_reference-t.gap_pp_real
write("matched_donor_comparisons.csv",t)
balance=read(TABLE/"match_generation_attempts.csv").set_index("control_id")
rows=[]
for (ds,method,cid),z in t.groupby(["dataset_id","method","control_id"],sort=True):
    all_real=int(z.gap_pp_real.notna().sum())
    zz=z[z.paired]
    n=len(zz)
    ok=n>=cfg["comparison"]["minimum_paired_per_draw"][ds]
    observed=zz.gap_pp_reference.mean()
    comparator=zz.gap_pp_real.mean()
    diff=observed-comparator
    rows.append({"dataset_id":ds,"method":method,"signature_id":OX,"signature_source":"CTRP","version":"fixed_full",
        "control_id":cid,"planned_donors":len(z),"real_estimable_donors":all_real,
        "reference_estimable_donors":int(z.gap_pp_reference.notna().sum()),
        "paired_donors":n,"full_real_donor_set":n==all_real,"eligible_reference":ok,
        "matched_donor_ids":"|".join(zz.donor_id),
        "reference_hold_donor_ids":"|".join(z.loc[z.gap_pp_reference.isna(),"donor_id"]),
        "real_gap_pp_comparator":comparator if n else np.nan,"reference_gap_pp":observed if n else np.nan,
        "reference_minus_real_pp":diff if n else np.nan,
        "positive_ref_gap":(observed>0 if ok else None),"reaches_real_gap":(diff>=-1e-10 if ok else None),
        "max_abs_match_SMD":balance.loc[cid,"max_abs_SMD"],"max_abs_donor_detection_gap":balance.loc[cid,"max_abs_detection"]})
r=pd.DataFrame(rows)
write("matched_reference_draw_comparisons.csv",r)
report=[]
for (ds,meth),a in r.groupby(["dataset_id","method"]):
    b=a[a.eligible_reference]
    n=len(b)
    above=int(b.reaches_real_gap.eq(True).sum())
    pos=int(b.positive_ref_gap.eq(True).sum())
    allp=b[b.full_real_donor_set]
    lo=float(beta.ppf(.025,above,n-above+1)) if n>=90 and above>0 else 0 if n>=90 else np.nan
    hi=float(beta.ppf(.975,above+1,n-above)) if n>=90 and above<n else 1 if n>=90 else np.nan
    rate=above/n if n else np.nan
    conclusion="HOLD_missing_draw_outcomes" if n<90 else "ordinary_reference_often_reaches" if rate>=.10 else "rare_in_this_reference_family" if rate<.05 else "HOLD_middle_range"
    donor_real=real[real.dataset_id.eq(ds)&real.method.eq(meth)].gap_pp
    report.append({"dataset_id":ds,"method":meth,"signature_id":OX,"signature_source":"CTRP","version":"fixed_full",
        "B":B,"n_eligible_draws":n,"n_full_donor_draws":len(allp),"n_reaches":above,
        "n_full_donor_draws_reaches":int(allp.reaches_real_gap.eq(True).sum()),"n_positive_gap":pos,
        "fraction_reaches":rate,"MC95_lower":lo,"MC95_upper":hi,
        "upper_fraction_if_all_failed_exceed":(above+B-n)/B,
        "donors_per_comparison_min":b.paired_donors.min(),"donors_per_comparison_max":b.paired_donors.max(),
        "real_eligible_donors":int(donor_real.notna().sum()),"registered_donors":len(donor_real),
        "real_all_estimable_gap_pp":donor_real.mean(),
        "ref_gap_median_pp":b.reference_gap_pp.median(),"ref_gap_min_pp":b.reference_gap_pp.min(),
        "ref_gap_max_pp":b.reference_gap_pp.max(),
        "interpretation_status":conclusion,"CI_scope":"Monte Carlo only, does not include sampling of donors"})
report=pd.DataFrame(report)
write("matched_reference_summary.csv",report)
jwrite(CHECK/"matched_reference_complete.json",{
 "utc":now(),"status":"ALL_99_ATTEMPTED","draw_rows":len(r),"donor_rows":len(t),
 "number_of_real_replay_rows":len(v),"reference_fingerprint_sha256":sha(root/"reference_signatures.json"),
 "n_outcomes_measured":int(contr.gap_pp.notna().sum()),
 "planned_failures_retained":int(contr.gap_pp.isna().sum()),
 "main_table_sha256":sha(TABLE/"matched_reference_summary.csv")})
print(report[["dataset_id","method","B","n_eligible_draws","n_reaches","real_all_estimable_gap_pp","interpretation_status"]].to_string(index=False))
