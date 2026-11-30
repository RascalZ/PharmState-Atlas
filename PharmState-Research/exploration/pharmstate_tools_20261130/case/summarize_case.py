"""Aggregate paired donor estimates and connect the prespecified single-drug endpoint."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from prepare_case import OUT, RESPONSE

SEED = 20261130
B = 20000

def summaries(x):
    x=np.asarray(x,dtype=float)
    if not len(x):
        return dict(mean=np.nan,ci_low=np.nan,ci_high=np.nan,loo_min=np.nan,loo_max=np.nan,n_positive=0)
    bounds=loo=[np.nan,np.nan]
    if len(x)>1:
        ix=np.random.default_rng(SEED).integers(0,len(x),size=(B,len(x)))
        bounds=np.quantile(x[ix].mean(axis=1),[.025,.975])
        loo=(x.sum()-x)/(len(x)-1)
    return dict(mean=x.mean(),ci_low=bounds[0],ci_high=bounds[1],loo_min=min(loo),loo_max=max(loo),n_positive=int((x>0).sum()))

def rhos(x,y):
    # Rank within resample, including mean ties for repeated donors.
    a=rankdata(np.atleast_2d(x),axis=1); b=rankdata(np.atleast_2d(y),axis=1)
    a-=a.mean(axis=1,keepdims=True);b-=b.mean(axis=1,keepdims=True)
    den=(np.square(a).sum(axis=1)*np.square(b).sum(axis=1))**.5
    return np.divide((a*b).sum(axis=1),den,out=np.full(den.shape,np.nan),where=den>0)

def main():
    d=pd.read_csv(OUT/"donor_effects.csv")
    assert not d.duplicated(["study","donor","model","geneset"]).any() and len(d)==126
    assert (d.status.eq("estimated")==d.effect.notna()).all()
    tab=[]; delta=[]; omit=[]
    for (s,g),frame in d.groupby(["study","geneset"]):
        pair=frame.pivot(index="donor",columns="model",values="effect")
        assert pair.isna().depth.equals(pair.isna().depth_cycle)
        for model, val in frame.groupby("model"):
            q=val.loc[val.effect.notna()].sort_values("donor")
            rec=dict(study=s,geneset=g,model=model,n_registered=len(val),n_eligible=len(q),high_n=int(q.high_n.sum()),low_n=int(q.low_n.sum()))
            tab.append(dict(**rec,**summaries(q.effect)))
            for donor in q.donor:
                omit.append(dict(study=s,geneset=g,model=model,omitted=donor,other_donors=len(q)-1,
                                 mean=q.loc[q.donor.ne(donor),"effect"].mean()))
        dx=pair.dropna().depth_cycle-pair.dropna().depth
        delta.append(dict(study=s,geneset=g,n_eligible=len(dx),**summaries(dx)))
    pd.DataFrame(tab).to_csv(OUT/"study_effects.csv",index=False)
    pd.DataFrame(delta).to_csv(OUT/"stage_change.csv",index=False)
    pd.DataFrame(omit).to_csv(OUT/"leave_one_donor_out.csv",index=False)
    raw=pd.read_csv(RESPONSE); raw["source_row"]=np.arange(len(raw))+2
    assay=raw.loc[raw.drug.eq("irinotecan") & raw.exposure_hours.eq(72)].copy()
    assert len(assay)==12 and assay.pdo_id.is_unique
    eligible=d.query("study=='krieger' and geneset=='primary' and model=='depth_cycle'")
    assert set(assay.pdo_id)==set(eligible.unit)
    pairs=eligible.merge(assay,left_on="unit",right_on="pdo_id",how="inner",validate="1:1")
    pairs["endpoint"]="proliferation_inhibition_AUC";pairs["auc"]=pairs.proliferation_inhibition_AUC
    assert np.isfinite(pairs.auc).all() and pairs.donor.is_unique
    fields=["donor","unit","study","drug","endpoint","exposure_hours","effect","auc","source_row","status","reason"]
    pairs[fields].to_csv(OUT/"auc_pairs.csv",index=False)
    xy=pairs.dropna(subset=["effect","auc"]).sort_values("donor")
    x=xy.effect.to_numpy();y=xy.auc.to_numpy(); n=len(x)
    val=low=hi=np.nan; nboot=0
    if n>=3:
        val=rhos(x,y)[0]
        ix=np.random.default_rng(SEED).integers(n,size=(B,n))
        boot=rhos(x[ix],y[ix]);finite=boot[np.isfinite(boot)];nboot=len(finite)
        if nboot and np.isfinite(val):low,hi=np.quantile(finite,[.025,.975])
    pd.DataFrame([dict(study="krieger",endpoint="proliferation_inhibition_AUC",n_pairs=n,rho=val,ci_low=low,ci_high=hi,bootstrap_finite=nboot,bootstrap_requested=B)]).to_csv(OUT/"auc_summary.csv",index=False)
    pd.DataFrame([dict(omitted=donor,rho=rhos(np.delete(x,i),np.delete(y,i))[0],n=n-1) for i,donor in enumerate(xy.donor)]).to_csv(OUT/"auc_leave_one_out.csv",index=False)

if __name__=="__main__":
    main()

