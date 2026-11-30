"""Trace each reference effect to identical culture units, donors, and native group sizes."""
from study import *
from scipy.stats import beta
import argparse

def j(values):return "|".join(map(str,values))
def matched_stats(z):
    if z.empty:return (0,0,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan)
    m=len(z);k=int(np.count_nonzero(z.control_mean>=z.real_same_mean))
    lo=0. if k==0 else beta.ppf(.025,k,m-k+1)
    hi=1. if k==m else beta.ppf(.975,k+1,m-k)
    med,low,high=np.quantile(z.control_mean,[.5,.025,.975],method="linear")
    return m,k,(k+1)/(m+1),med,low,high,lo,hi
def rowstat(z):
    return dict(zip(("m","k","smoothed_upper","control_median","control_p025","control_p975","MC_low","MC_high"),matched_stats(z)))
def avg(z):return z.mean() if len(z) else np.nan
def one_study(study,m,real_tab):
    cbank=load(CHK/(study+"_bank.json"));accepted=list(cbank["accepted_ids"])
    plan=read(PROJECT/current_source_path(cbank["attempts_file"]["path"]));plan=plan[plan.dataset_id.eq(study)].copy()
    assert len(plan)==199 and set(plan[plan.match_pass].set_id)==set(accepted)
    records=[];groups=[]
    for u in m.itertuples():
        a=read(FIT/"controls"/u.unit_id/"unit_effects.csv")
        assert a.set_id.tolist()==accepted
        b=plan[["set_id","match_pass","reason"]].rename(columns={"reason":"match_reason"}).merge(a,on="set_id",how="left",validate="one_to_one")
        # A bank rejection has no cell/score/model counts. A physically absent culture retains its frozen registration.
        b["dataset_id"]=study;b["donor_id"]=u.donor_id;b["unit_id"]=u.unit_id;b["gsm"]=u.gsm;b["n_registered"]=u.n_registered;b["input_present"]=u.input_present
        b.loc[~b.match_pass,"status"]="HOLD_MATCH";b.loc[~b.match_pass,"reason"]=b.loc[~b.match_pass,"match_reason"]
        old=real_tab.loc[u.unit_id]
        for source,target in [("true_effect","real_effect"),("fit_S","real_fit_S"),("fit_R","real_fit_R"),("status","real_status"),("reason","real_reason")]:
            b[target]=old[source]
        b["paired_unit"]=b.effect.notna()&np.isfinite(old.true_effect);b["control_bank"]=cbank["selected_bank"]
        records.append(b)
        if u.input_present:groups.append(read(ROOT/"scores/controls"/u.unit_id/"group_audit.csv"))
    units=pd.concat(records,ignore_index=True)
    write(TAB/(study+"_unit_controls.csv.gz"),units,gz=True)
    if groups:write(TAB/(study+"_method_denominators.csv.gz"),pd.concat(groups,ignore_index=True),gz=True)
    rr=real_tab[real_tab.dataset_id.eq(study)]
    registered=sorted(m.donor_id.unique());active=sorted(rr[rr.true_effect.notna()].donor_id.unique())
    real_donors=rr.groupby("donor_id").agg(n_units=("true_effect","count"),real_all_mean=("true_effect","mean"),S=("fit_S","sum"),R=("fit_R","sum"))
    tally=[]
    for (setid,donor),z in units.groupby(["set_id","donor_id"],sort=True):
        yes=z[z.paired_unit]
        t=real_donors.loc[donor]
        tally.append(dict(dataset_id=study,bank=cbank["selected_bank"],set_id=setid,donor_id=donor,
             registered_units=len(z),true_eligible_units=int(t.n_units),control_eligible_units=int(z.effect.notna().sum()),
             paired_units=len(yes),units=j(yes.unit_id),registered_unit_ids=j(z.unit_id),real_all_mean=t.real_all_mean,
             real_same=avg(yes.real_effect),control=avg(yes.effect),control_minus_real=avg(yes.effect)-avg(yes.real_effect),
             real_same_S=int(yes.real_fit_S.sum()),real_same_R=int(yes.real_fit_R.sum()),
             control_same_S=int(yes.fit_S.sum()),control_same_R=int(yes.fit_R.sum()),match_pass=bool(z.match_pass.iloc[0]),
             hold_reasons=j(sorted(set(z.loc[~z.paired_unit,"reason"].dropna())|set(z.loc[~z.paired_unit,"real_reason"].dropna())))))
    d=pd.DataFrame(tally)
    ns=len(registered);ne=len(active)
    sets=[]
    for setid,z in d.groupby("set_id"):
        q=z[z.control.notna()].sort_values("donor_id")
        n=len(q)
        sets.append(dict(dataset_id=study,bank=cbank["selected_bank"],set_id=setid,match_pass=bool(z.match_pass.iloc[0]),
             n_registered_donors=ns,n_real_eligible_donors=ne,n_paired_donors=n,n_real_eligible_units=int(rr.true_effect.notna().sum()),
             n_paired_units=int(q.paired_units.sum()),donors=j(q.donor_id),units=j(q.units),
             real_same_mean=avg(q.real_same),control_mean=avg(q.control),control_minus_real=avg(q.control)-avg(q.real_same),
             control_reaches_real=bool(q.control.mean()>=q.real_same.mean()) if n else None,
             all_registered=n==ns,all_real_eligible_donors=n==ne and ne>0,
             all_real_eligible_units=q.paired_units.sum()==rr.true_effect.notna().sum() and ne>0,
             real_S=q.real_same_S.sum(),real_R=q.real_same_R.sum(),control_S=q.control_same_S.sum(),control_R=q.control_same_R.sum(),
             reason="" if n==ns else ("match_quality" if not z.match_pass.iloc[0] else ("no_paired_support" if not n else "partial_registered_roster"))))
    se=pd.DataFrame(sets)
    donors=[]
    for donor,q in d.groupby("donor_id"):
        ev=q[q.control.notna()].copy()
        t=real_donors.loc[donor]
        donorunits=rr[rr.donor_id.eq(donor)&rr.true_effect.notna()]
        v=ev.rename(columns={"control":"control_mean","real_same":"real_same_mean"})
        donors.append(dict(dataset_id=study,donor_id=donor,true_effect=t.real_all_mean,true_fit_units=int(t.n_units),unit_ids=j(donorunits.index),
            true_S=int(t.S),true_R=int(t.R),direction=("HOLD" if pd.isna(t.real_all_mean) else "positive" if t.real_all_mean>0 else "negative" if t.real_all_mean<0 else "zero"),
            near_zero=bool(t.n_units and abs(t.real_all_mean)<.01),control_S_min=ev.control_same_S.min(),control_S_median=ev.control_same_S.median(),control_S_max=ev.control_same_S.max(),
            control_R_min=ev.control_same_R.min(),control_R_median=ev.control_same_R.median(),control_R_max=ev.control_same_R.max(),**rowstat(v)))
    summaries=[]
    for scope,valid in (("registered_full",se.all_registered),("eligible_donor_full",se.all_real_eligible_donors),("eligible_unit_full",se.all_real_eligible_units)):
        q=se[valid&se.match_pass]
        summaries.append(dict(dataset_id=study,scope=scope,bank=cbank["selected_bank"],n_registered=ns,n_true_eligible=ne,true_eligible_units=int(rr.true_effect.notna().sum()),
            real_original_mean=real_donors.real_all_mean.mean(),true_positive=int(real_donors.real_all_mean.gt(0).sum()),real_fit_S=int(rr.fit_S.sum()),real_fit_R=int(rr.fit_R.sum()),
            planned=199,match_pass=len(accepted),match_fail=199-len(accepted),some_coverage=int(se.n_paired_donors.gt(0).sum()),
            partial_registered=int((se.n_paired_donors.gt(0)&~se.all_registered).sum()),zero_coverage=int((se.n_paired_donors==0).sum()),
            real_common_mean_min=q.real_same_mean.min(),real_common_mean_max=q.real_same_mean.max(),**rowstat(q)))
    partial=[]
    for n,z in se.groupby("n_paired_donors"):
        q=z[z.n_paired_donors.gt(0)&z.match_pass]
        partial.append(dict(dataset_id=study,n_paired_donors=n,planned=199,n_sets=len(z),n_same_donor_ranks=len(q),
             real_same_min=q.real_same_mean.min(),real_same_median=q.real_same_mean.median(),real_same_max=q.real_same_mean.max(),
             set_ids=j(z.set_id),**rowstat(q)))
    ls=[]
    # Excluding a donor may rescue a previously incomplete set; report both denominator conventions.
    for target,people,tag in [("registered",registered,"all_registered"),("real_eligible",active,"all_real_eligible_donors")]:
        for omitted in people:
            rem=sorted(set(people)-{omitted})
            subset=d[d.donor_id.isin(rem)&d.control.notna()]
            a=subset.groupby("set_id").agg(n=("control","size"),control_mean=("control","mean"),real_same_mean=("real_same","mean"))
            for method,idx in [("fixed_full_control_bank",se.set_index("set_id").index[se[tag]]),("all_covering_remaining_donors",se.set_id)]:
                q=a[a.index.isin(idx)&a.n.eq(len(rem))]
                ls.append(dict(dataset_id=study,target=target,denominator_rule=method,omitted_donor=omitted,remaining_donors=len(rem),
                     real_all_remaining=real_donors.loc[rem,"real_all_mean"].mean() if rem else np.nan,
                     real_same_min=q.real_same_mean.min(),real_same_max=q.real_same_mean.max(),**rowstat(q)))
    return [pd.DataFrame(v) for v in (d,se,donors,summaries,partial,ls)]
def main(phase):
    ro=roster(phase);real_tab=read(TAB/(phase+"_real_replay.csv")).set_index("unit_id",verify_integrity=True)
    allparts=[one_study(s,ro[ro.dataset_id.eq(s)],real_tab) for s in (PRIMARY if phase=="primary" else EXTRA)]
    labels=["donor_by_control","study_by_control","donor_summary","study_ranking","coverage_distribution","leave_one_donor_out"]
    out={}
    for i,k in enumerate(labels):
        out[k]=pd.concat([v[i] for v in allparts],ignore_index=True);p=TAB/(phase+"_"+k+(".csv.gz" if i==0 else ".csv"));write(p,out[k],gz=i==0)
    ss=out["study_ranking"];print(ss[ss.scope.eq("registered_full")][["dataset_id","n_registered","n_true_eligible","real_original_mean","m","k","smoothed_upper","control_median","control_p025","control_p975"]].to_string(index=False),flush=True)
    if phase=="primary":
        q=ss[ss.scope.eq("registered_full")];go=(q.match_pass>=190)&(q.m>=100)&(q.smoothed_upper<=.05)
        decision={"decided_at":now(),"expand":bool(go.all()),"rule":load(ROOT/"protocol.json")["extension_rule"],"sources":[ack(TAB/"primary_study_ranking.csv"),ack(ROOT/"protocol.json")],
                  "primary":q[["dataset_id","planned","match_pass","m","k","smoothed_upper"]].replace({np.nan:None}).to_dict("records"),
                  "status_by_study":dict(zip(q.dataset_id,go.astype(bool)))}
        save(CHK/"expansion_decision.json",decision)
    event(phase+"_ranked","Complete, partial on identical donors/culture units, and both leave-one-donor denominators recorded")
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("phase");main(a.parse_args().phase)
