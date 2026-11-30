"""Report complete-nine results and both prespecified leave-one rules, one bank at a time."""
from context import *

def summary(real,controls):
    r=np.asarray(real,dtype=float); c=np.asarray(controls,dtype=float)
    assert r.shape==c.shape and np.all(np.isfinite(r)) and np.all(np.isfinite(c))
    m=len(c)
    if not m:
        return dict(rank_m=0,rank_k=0,smoothed_upper=np.nan,real_min=np.nan,real_max=np.nan,
                    control_min=np.nan,control_p025=np.nan,control_q25=np.nan,control_median=np.nan,
                    control_q75=np.nan,control_p975=np.nan,control_max=np.nan)
    quant=np.quantile(c,[0,.025,.25,.5,.75,.975,1],method="linear")
    k=int((c>=r).sum())
    return dict(rank_m=m,rank_k=k,smoothed_upper=(k+1)/(m+1),real_min=float(r.min()),real_max=float(r.max()),
                **dict(zip(("control_min","control_p025","control_q25","control_median","control_q75","control_p975","control_max"),quant)))

def main():
    u=read(ROOT/"inputs/units.csv")
    archive=read(OLD/"tables/primary_real_replay.csv").query("dataset_id==@STUDY").set_index("unit_id")
    real=[]; member=[]
    fits=[]
    for z in u.itertuples(index=False):
        row=read(ROOT/"fits/REAL"/z.unit_id/"unit_effects.csv").iloc[0]
        orig=archive.loc[z.unit_id]
        assert row.status==orig.status and (row.fit_high,row.fit_low)==(orig.fit_S,orig.fit_R)
        assert abs(row.effect-orig.true_effect)<1e-12
        real.append(dict(version=VERSION,dataset_id=STUDY,signature_id="sig-20898",unit_id=z.unit_id,donor_id=z.donor_id,
            donor=z.donor,GEX_gsm=z.GEX_gsm,n_registered=z.n_registered,real_status=row.status,real_reason=row.reason,
            real_raw_high=row.n_original_S,real_raw_low=row.n_original_R,real_high=row.fit_high,real_low=row.fit_low,
            var_high=row.var_high,var_low=row.var_low,real_effect=row.effect,archived_effect=orig.true_effect,
            abs_archive_delta=abs(row.effect-orig.true_effect),source_file="fits/REAL/"+z.unit_id+"/unit_effects.csv"))
        for bank in ("A","B"):
            source=ROOT/"fits"/bank/z.unit_id/"unit_effects.csv"
            m=read(source)
            assert m.set_id.tolist()==ids(bank)
            m["source_fit_file"]=source.relative_to(ROOT).as_posix();m["source_fit_line"]=np.arange(2,201)
            fits.append(m)
    rt=pd.DataFrame(real); write(TAB/"real_by_donor.csv",rt)
    rc=rt.set_index("donor_id")
    f=pd.concat(fits,ignore_index=True)
    f=f.rename(columns={"version":"outcome_version","signature_id":"model_term","fit_high":"control_fit_high","fit_low":"control_fit_low",
                        "effect":"control_cycle_effect","status":"control_status","reason":"control_reason"})
    kept=["dataset_id","unit_id","donor_id","GEX_gsm","bank","set_id","n_registered","both_groupable","finite_outcome",
        "n_original_finite","n_original_S","n_original_R","n_complete_S","n_complete_R","n_support_S","n_support_R",
        "D_low","D_high","n_mixed_S","n_mixed_R","design_rank","design_columns","scaled_kappa","G_residual_fraction",
        "var_high","var_low","control_fit_high","control_fit_low","control_status","control_reason","control_cycle_effect",
        "source_fit_file","source_fit_line"]
    f=f[kept].merge(rt[["unit_id","donor_id","GEX_gsm","real_status","real_reason","real_high","real_low","real_effect"]],
                     on=["unit_id","donor_id","GEX_gsm"],validate="many_to_one")
    f.insert(0,"version",VERSION);f.insert(2,"signature_id","sig-20898")
    blind=read(V1/"tables/donor_controls.csv")[["unit_id","bank","set_id","both_finite","match_pass","supported_high","supported_low"]]
    f=f.merge(blind,on=["unit_id","bank","set_id"],validate="one_to_one")
    f["paired_unit"]=f.match_pass & f.real_status.eq("eligible_support") & f.control_status.eq("eligible_support") & np.isfinite(f.real_effect) & np.isfinite(f.control_cycle_effect)
    f["meets_real_donor"]=pd.array(np.where(f.paired_unit,f.control_cycle_effect>=f.real_effect,None),dtype="boolean")
    f["delta_control_minus_real"]=np.where(f.paired_unit,f.control_cycle_effect-f.real_effect,np.nan)
    f=f.sort_values(["bank","set_id","donor_id"]).reset_index(drop=True)
    assert len(f)==2*199*9 and not f.duplicated(["bank","set_id","donor_id"]).any()
    write(TAB/"donor_controls.csv",f)
    pre=read(V1/"tables/donor_summary.csv").set_index(["bank","donor_id"])
    bsets=read(V1/"tables/control_summary.csv").set_index(["bank","set_id"])
    cl=[];ds=[];bs=[];loo=[];lc=[]
    def base(bank):
        return {"version":VERSION,"dataset_id":STUDY,"signature_id":"sig-20898","bank":bank}
    for bank in ("A","B"):
        z=f[f.bank.eq(bank)]
        for sid,g in z.groupby("set_id",sort=True):
            t=g[g.paired_unit]
            reg=bsets.loc[(bank,sid)]
            assert list(g.donor_id)==list(rt.donor_id) and t.unit_id.nunique()==len(t)
            c=t.control_cycle_effect.mean(); r=t.real_effect.mean()
            cl.append(dict(**base(bank),set_id=sid,source_id=sid.split("_")[1],full_list_sha256=reg.full_list_sha256,
                mapped_list_sha256=reg.mapped_list_sha256,match_pass=bool(g.match_pass.all()),planned_donors=9,
                n_donors=len(t),n_paired_units=t.unit_id.nunique(),paired_unit_ids="|".join(t.unit_id),full_nine=len(t)==9,
                status="FULL_9" if len(t)==9 else "PARTIAL" if len(t) else "ZERO",
                real_same_mean=r,control_mean=c,control_minus_real=c-r,reaches_real=(bool(c>=r) if len(t) else None),
                real_high=int(t.real_high.sum()),real_low=int(t.real_low.sum()),
                control_fit_high=int(t.control_fit_high.sum()),control_fit_low=int(t.control_fit_low.sum()),
                held_unit_reasons="|".join(g.loc[~g.paired_unit,"unit_id"]+":"+
                    g.loc[~g.paired_unit,"control_reason"].fillna("")+"/"+g.loc[~g.paired_unit,"real_reason"].fillna(""))))
        each=pd.DataFrame([row for row in cl if row["bank"]==bank]); eligible=each[each.full_nine & each.match_pass]
        full=list(eligible.set_id)
        res=summary(eligible.real_same_mean,eligible.control_mean)
        bs.append(dict(**base(bank),n_planned=len(each),n_match_pass=int(each.match_pass.sum()),n_donors=9,n_registered_nuclei=int(u.n_registered.sum()),
            n_technical_full9=int(bsets.loc[bank].n_technical_donors.eq(9).sum()),n_partial=int(each.n_donors.between(1,8).sum()),
            n_zero=int(each.n_donors.eq(0).sum()),n_fitted_donor_pairs=int(z.paired_unit.sum()),positive_real_donors=int(rt.real_effect.gt(0).sum()),
            real_mean=rt.real_effect.mean(),real_high=int(rt.real_high.sum()),real_low=int(rt.real_low.sum()),**res,
            rank_status="COMPUTED_LOCAL_EXPLORATORY",frozen_design="CRC-DD-R3-v1.0",outcome_version=Y,
            max_control_id="|".join(eligible.loc[eligible.control_mean.eq(eligible.control_mean.max()),"set_id"])))
        for donor,g in z.groupby("donor_id",sort=True):
            q=g[g.paired_unit]
            prior=pre.loc[(bank,donor)]; t=rc.loc[donor]
            ds.append(dict(**base(bank),donor_id=donor,unit_id=t.unit_id,GEX_gsm=t.GEX_gsm,n_registered=t.n_registered,
                real_effect=t.real_effect,real_high=t.real_high,real_low=t.real_low,near_zero=0<abs(t.real_effect)<.01,
                control_fit_high_min=q.control_fit_high.min(),control_fit_high_max=q.control_fit_high.max(),
                control_fit_low_min=q.control_fit_low.min(),control_fit_low_max=q.control_fit_low.max(),
                down_detect_gap_median_pp=prior.down_detect_gap_median_pp,n_down_detect_gap_gt3pp=prior.n_down_detect_gap_above3pp,
                original_down_detect_gap_median_pp=prior.original_down_detect_gap_median_pp,original_n_down_detect_gap_gt3pp=prior.original_n_down_detect_gap_above3pp,
                original_rank_k=prior.archive_k,original_rank_m=prior.archive_m,
                **summary(q.real_effect,q.control_cycle_effect)))
            rem=z[z.donor_id.ne(donor)&z.paired_unit]
            pooled=rem.groupby("set_id").agg(n_remaining=("donor_id","nunique"),control_mean=("control_cycle_effect","mean"),real_same_mean=("real_effect","mean")).reindex(ids(bank))
            pooled["n_remaining"]=pooled.n_remaining.fillna(0).astype(int)
            pooled["all_eight"]=pooled.n_remaining.eq(8)
            pooled["fixed_full_nine"]=pooled.index.isin(full)&pooled.all_eight
            for sid,row in pooled.iterrows():
                lc.append(dict(**base(bank),omitted_donor=donor,set_id=sid,n_remaining=int(row.n_remaining),
                    fixed_full_nine=bool(row.fixed_full_nine),all_eight=bool(row.all_eight),control_mean=row.control_mean,real_same_mean=row.real_same_mean))
            for mode,valid in (("fixed_full_nine",pooled.fixed_full_nine),("all_covering_eight",pooled.all_eight)):
                h=pooled[valid]
                loo.append(dict(**base(bank),omitted_donor=donor,denominator_rule=mode,remaining_donors=8,
                    real_remaining=rc.loc[rc.index!=donor,"real_effect"].mean(),**summary(h.real_same_mean,h.control_mean)))
    for name,data in [("control_summary",cl),("bank_summary",bs),("donor_summary",ds),("leave_one_donor",loo),("leave_one_by_control",lc)]:
        write(TAB/(name+".csv"),data)
    hist=read(OLD/"tables/primary_study_ranking.csv").query("scope=='registered_full'").copy()
    hist.insert(0,"version","R3-original-v1.0");write(TAB/"archive_original.csv",hist)
    print(pd.DataFrame(bs)[["bank","real_mean","rank_k","rank_m","control_min","control_p025","control_median","control_p975","control_max"]].to_string(index=False),flush=True)
    print(pd.DataFrame(ds).loc[lambda t:t.donor_id.str.endswith(("P005","P007")),["bank","donor_id","real_effect","rank_k","rank_m","control_median"]].to_string(index=False),flush=True)
if __name__=="__main__": main()
