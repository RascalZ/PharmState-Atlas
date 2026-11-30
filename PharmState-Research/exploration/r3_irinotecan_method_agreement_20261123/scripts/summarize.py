"""Aggregate cultures within donors, then donors within each study. Keep explicit matched-culture cohorts."""
from agreement import *
from itertools import product

OLD=("original_ucell","original_bcs")
ALL=OLD+COMPS
def join(x):return "|".join(map(str,x))
def total(s):return s.sum(min_count=1)
def fixed_contrasts():
    g=read(TAB/"unit_effects.csv")
    src=selected(UNIT)
    meta=read(TAB/"unit_membership.csv")[[*UKEY,"input_present","both_groupable","uS_bR","uR_bS"]]
    z=g.rename(columns={"n_original_S":"raw_S","n_original_R":"raw_R","n_support_S":"depth_S","n_support_R":"depth_R"})[
        UKEY+["comparison","n_registered","raw_S","raw_R","depth_S","depth_R","fit_S","fit_R","status","reason","effect164","effect312"]].copy()
    original=src[UKEY+["method","n_registered","reduced_orig_S","reduced_orig_R","reduced_support_S","reduced_support_R","reduced_reason","paired_reduced","paired_full"]].copy()
    original=original.rename(columns={"method":"comparison","reduced_orig_S":"raw_S","reduced_orig_R":"raw_R",
        "reduced_support_S":"depth_S","reduced_support_R":"depth_R","reduced_reason":"reason","paired_reduced":"effect164","paired_full":"effect312"})
    original["comparison"]=original.comparison.map(dict(zip(METHODS,OLD)))
    original["status"]=np.where(original.effect164.notna(),"eligible_support","HOLD")
    for arm in ("S","R"):original["fit_"+arm]=original["depth_"+arm].where(original.effect164.notna(),0)
    z=pd.concat([z,original],ignore_index=True).merge(meta,on=UKEY,validate="many_to_one")
    assert len(z)==83*5 and not z[UKEY+["comparison"]].duplicated().any()
    qual=read(CRC/"tables/study_qualification.csv")[["dataset_id","model","measurement"]]
    return z.merge(qual,on="dataset_id",validate="many_to_one")

class DonorDraws:
    """A shared donor-identity stream. Thinning to each eligible cohort retains its exact bootstrap size."""
    def __init__(self,unit):
        self.people={s:sorted(unit[unit.dataset_id.eq(s)].donor_id.unique()) for s in STUDIES}
        self.stream={};self.cache={}
        rng=np.random.default_rng(SEED)
        for s,ids in self.people.items():
            self.stream[s]=rng.integers(len(ids),size=(20000,128),dtype=np.int16)
    def indices(self,s,ids):
        key=(s,tuple(ids))
        if key not in self.cache:
            lookup=np.full(len(self.people[s]),-1,dtype=int)
            for i,d in enumerate(ids):lookup[self.people[s].index(d)]=i
            z=lookup[self.stream[s]]
            ok=z>=0
            assert (ok.sum(axis=1)>=len(ids)).all()
            mask=ok & (np.cumsum(ok,axis=1)<=len(ids))
            self.cache[key]=z[mask].reshape(len(z),len(ids))
        return self.cache[key]

def donor_rows(unit):
    out=[]
    for (s,p,c),z in unit.groupby(DKEY+["comparison"],sort=True):
        q=z[z.effect164.notna()].sort_values("unit_id")
        item={"dataset_id":s,"donor_id":p,"comparison":c,"point_id":s+"/"+p+"/"+c,
              "culture_model":z.model.iloc[0],"measurement":z.measurement.iloc[0],
              "n_registered_units":len(z),"n_input_units":int(z.input_present.sum()),"n_groupable_units":int(z.both_groupable.sum()),
              "n_fit_units":len(q),"registered_units":join(z.unit_id),"fit_units":join(q.unit_id),"registered_cells":z.n_registered.sum(),
              "input_observed_cells":z[z.input_present].n_registered.sum(),"raw_S_known_units":total(z.raw_S),"raw_R_known_units":total(z.raw_R),
              "depth_S_known_units":total(z.depth_S),"depth_R_known_units":total(z.depth_R),
              "S":int(q.fit_S.sum()),"R":int(q.fit_R.sum()),"effect164":q.effect164.mean(),"effect312":q.effect312.mean() if q.effect312.notna().all() else np.nan,
              "hold_units":join(z.loc[z.effect164.isna(),"unit_id"]),"hold_reasons":join(sorted(z.loc[z.effect164.isna(),"reason"].dropna().unique())),
              "status":"estimable" if len(q) else "HOLD"}
        out.append(item)
    d=pd.DataFrame(out)
    d["signed_direction"]=np.select([d.effect164.isna(),d.effect164>0,d.effect164<0],["HOLD","positive","negative"],default="zero")
    d["near_zero"]=d.effect164.notna()&d.effect164.abs().lt(.01)
    return d

def summarize(d,stream,scope,stat="effect164",record_loo=True):
    sums=[];loo=[]
    for (s,c),z in d.groupby(["dataset_id","comparison"]):
        v=z[z[stat].notna()].sort_values("donor_id")
        y=v[stat].to_numpy();people=v.donor_id.tolist();n=len(y)
        item={"dataset_id":s,"scope":scope,"comparison":c,"outcome":stat,"registered_donors":len(stream.people[s]),
              "n_donors":n,"n_units":int(v.n_fit_units.sum()),"donors":join(people),"units":join(v.fit_units),
              "S":int(v.S.sum()),"R":int(v.R.sum()),"mean":y.mean() if n else np.nan,"min":min(y) if n else np.nan,"max":max(y) if n else np.nan,
              "positive":int((y>0).sum()),"negative":int((y<0).sum()),"zero":int((y==0).sum()),"near_zero":int((abs(y)<.01).sum()),
              "reverse_donors":join(v.loc[v[stat]<0,"donor_id"]),"near_zero_donors":join(v.loc[v[stat].abs()<.01,"donor_id"]),
              "ci_low":np.nan,"ci_high":np.nan,"loo_min":np.nan,"loo_max":np.nan}
        if n>=6:
            draw=stream.indices(s,people)
            item["ci_low"],item["ci_high"]=np.quantile(y[draw].mean(axis=1),[.025,.975])
        if n>=3:
            lv=(sum(y)-y)/(n-1)
            item["loo_min"],item["loo_max"]=min(lv),max(lv)
            if record_loo:
                for p,val in zip(people,lv):
                    loo.append({"dataset_id":s,"scope":scope,"comparison":c,"outcome":stat,"omitted_donor":p,"remaining_n":n-1,"mean":val})
        sums.append(item)
    return sums,loo

def main():
    require(load(CHK/"support_freeze.json")["artifacts"])
    u=fixed_contrasts()
    d=donor_rows(u)
    hist=selected(DONOR).copy();hist["comparison"]=hist.method.map(dict(zip(METHODS,OLD)))
    vv=d[d.comparison.isin(OLD)].merge(hist,on=DKEY+["comparison"],validate="one_to_one")
    np.testing.assert_allclose(vv.effect164,vv.effect_164_paired,atol=1e-12,equal_nan=True)
    stream=DonorDraws(u)
    scopes={"own":ALL,"both_vs_ucell_only":("both","ucell_only"),"both_vs_bcs_only":("both","bcs_only"),
            "single_vs_single":("ucell_only","bcs_only"),"three_groups":COMPS,"both_vs_original":OLD+("both",),"all_five":ALL}
    common=[];study=[];loos=[]
    for name,cs in scopes.items():
        sub=u[u.comparison.isin(cs)].copy()
        if name!="own":
            good=sub.groupby(UKEY).effect164.transform("count").eq(len(cs))
            sub.loc[~good,["effect164","effect312"]]=np.nan
            sub.loc[~good,"reason"]="not_all_compared_groups_estimable_in_unit"
        ds=donor_rows(sub)
        common.append(ds.assign(scope=name))
        for field in ("effect164","effect312"):
            summary,leave=summarize(ds,stream,name,field);study.extend(summary);loos.extend(leave)
    common=pd.concat(common,ignore_index=True)
    # Only compare gene-set versions on the same supported rows of the same units.
    versions=u.copy();versions["effect164"]=versions.effect164-versions.effect312
    vd=donor_rows(versions)
    ss,ls=summarize(vd,stream,"same_IDs_164_minus_312");study.extend(ss);loos.extend(ls)
    a=read(TAB/"rank_depth_matched_effects.csv")
    uidx=u.set_index(UKEY+["comparison"],verify_integrity=True)
    confirm=[];mdon=[];mstudy=[]
    for choice in COMPS[1:]:
        sub=a[a.pair.eq(choice)&a.pair_eligible].copy()
        for phase in ("before","after"):
            arr=[]
            for w in sub.itertuples(index=False):
                k=(w.dataset_id,w.donor_id,w.unit_id,w.comparison)
                row=uidx.loc[k].to_dict();row.update(dict(zip(UKEY+["comparison"],k)))
                if phase=="after":
                    row.update(effect164=w.effect164,fit_S=w.matched_S,fit_R=w.matched_R,effect312=np.nan)
                arr.append(row)
            observed=pd.DataFrame(arr)
            if observed.empty:continue
            ds=donor_rows(observed)
            wide=ds.pivot(index=DKEY,columns="comparison",values="effect164")
            dv=ds[ds.comparison.eq("both")].copy()
            dv["effect164"]=[wide.loc[(v.dataset_id,v.donor_id),"both"]-wide.loc[(v.dataset_id,v.donor_id),choice] for v in dv.itertuples()]
            dv["comparison"]="both_minus_"+choice
            # Difference row records counts in each group via the two component rows, avoiding double counting.
            together=pd.concat([ds,dv],ignore_index=True)
            together["pair"]=choice;together["phase"]=phase
            mdon.append(together)
            sums,ls=summarize(together,stream,"rank_depth_"+choice+"_"+phase)
            mstudy.extend([dict(v,pair=choice,phase=phase) for v in sums]);loos.extend(ls)
    write(TAB/"all_unit_effects.csv",u);write(TAB/"donor_effects.csv",d)
    write(TAB/"common_unit_donors.csv",common)
    write(TAB/"study_summary.csv",study);write(TAB/"leave_one_donor_out.csv",loos)
    write(TAB/"rank_depth_matched_donors.csv",pd.concat(mdon,ignore_index=True));write(TAB/"rank_depth_matched_studies.csv",mstudy)
    a=read(TAB/"ATAC_effects.csv");a["donor"]=a.donor_id.str.split("::").str[-1]
    prev=selected(TBL_A)
    figA=[]
    for w in a.itertuples():
        for c in ("both",*OLD):
            if c=="both":
                beta,Z,nS,nR=w.effect164,w.effect_ATAC_Z,w.fit_S,w.fit_R
            else:
                v=prev[prev.donor.eq(w.donor)&prev.method.eq(dict(zip(OLD,METHODS))[c])].iloc[0]
                beta,Z,nS,nR=v.same_RNA_M2,v.same_ATAC_Z_M2,v.n_joint_S,v.n_joint_R
            figA.append(dict(donor=w.donor,unit_id=w.unit_id,comparison=c,same_RNA_M2=beta,same_ATAC_Z_M2=Z,S=nS,R=nR))
    write(FIG/"CRC_ATAC_source.csv",figA)
    modrows=[]; modloo=[]
    for field in ("same_RNA_M2","same_ATAC_Z_M2"):
        mv=pd.DataFrame(figA).assign(dataset_id="GSE294559",n_fit_units=1)
        mv["donor_id"]="GSE294559::"+mv.donor;mv["fit_units"]=mv.unit_id
        sums,ls=summarize(mv,stream,"same_nuclei_joint_M2",field)
        for v in sums:
            if field=="same_ATAC_Z_M2":
                v["near_zero"]=None;v["near_zero_donors"]=None
        modrows.extend(sums);modloo.extend(ls)
    write(TAB/"ATAC_study_summary.csv",modrows);write(TAB/"ATAC_leave_one_out.csv",modloo)
    write(FIG/"donor_figure_source.csv",d)
    write(TAB/"exceptions_and_HOLD.csv",d[d.status.eq("HOLD")|d.signed_direction.isin(["negative","zero"])|d.near_zero])
    event("estimates_aggregated","Culture M1, equal-donor studies, synchronous donor-block draws, RNA/ATAC and rank-depth sensitivity completed",["statistical-analysis"])
    print(pd.DataFrame(study).query("scope=='own' and outcome=='effect164' and comparison in @COMPS")[["dataset_id","comparison","n_donors","positive","mean","S","R"]].to_string(index=False))
if __name__=="__main__":main()
