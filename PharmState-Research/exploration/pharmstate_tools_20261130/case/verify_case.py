"""Independent raw-column audit and independent natural cubic spline contrast."""
from pathlib import Path
import hashlib
import json
import platform
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from prepare_case import OUT, PROJECT, HIST, GMT, write_json, sha
from source_paths import current_source_path

def natural(x):
    """Alternate restricted-cubic basis with boundary and type-7 interior knots."""
    z = (x-min(x))/(max(x)-min(x))
    knots = np.quantile(z, [0,1/3,2/3,1])
    assert len(np.unique(knots)) == 4
    def trunc(k):
        return (np.maximum(z-k,0)**3 - np.maximum(z-1,0)**3)/(1-k)
    a,b,c = [trunc(k) for k in knots[:3]]
    return np.column_stack((z,a-c,b-c))

def fit(y,g,terms):
    nuisance = np.column_stack((np.ones(len(y)),*terms))
    r = g - nuisance @ np.linalg.lstsq(nuisance,g,rcond=None)[0]
    return float(r@y/(r@g))

def native_sentinel(u,detected,all_results):
    rdr=PROJECT/current_source_path(u.raw_folder)
    genes=(rdr/"genes.txt").read_text(encoding="utf-8-sig").splitlines()
    weights=np.isin(genes,detected.gene)
    assert int(weights.sum())==len(detected)
    ptr=np.fromfile(rdr/"p.bin",dtype="<i4")
    xi=np.memmap(rdr/"i.bin",dtype="<i4",mode="r");xv=np.memmap(rdr/"x.bin",dtype="<f8",mode="r")
    tab=pd.read_csv(OUT/"cells"/(u.unit+".csv.gz"));y=[]
    for start,end in zip(ptr[:-1],ptr[1:]):
        counts=xv[start:end]; genes_index=xi[start:end]
        y.append(np.log1p(1e4*(counts[weights[genes_index]]/sum_numpy(counts))).sum()/len(detected))
    y=np.array(y);err=float(np.max(np.abs(y-tab.primary)))
    assert err<1e-10
    case=pd.read_csv(PROJECT/current_source_path(u.case_file),usecols=["cell_id","D","cycle_program__common_raw4_remove_all11","sig-20898__bcs__label","sig-20898__ucell_signed__label"])
    assert tab.cell_id.equals(case.cell_id)
    hi=(case["sig-20898__bcs__label"]=="pred_S")&(case["sig-20898__ucell_signed__label"]=="pred_S")
    lo=(case["sig-20898__bcs__label"]=="pred_R")&(case["sig-20898__ucell_signed__label"]=="pred_R")
    depth=case.D.to_numpy();cyc=case["cycle_program__common_raw4_remove_all11"].to_numpy()
    eligible=(hi|lo).to_numpy()
    for x in (depth,cyc):
        lh,uh=np.quantile(x[hi],[.05,.95]);ll,ul=np.quantile(x[lo],[.05,.95])
        eligible&=(x>=max(lh,ll))&(x<=min(uh,ul))
    p=all_results.loc[(all_results.unit==u.unit)&(all_results.geneset=="primary")].set_index("model")
    high=int((eligible&hi).sum());low=int((eligible&lo).sum())
    assert (p.high_n==high).all() and (p.low_n==low).all()
    rec=dict(unit=u.unit,max_abs_raw_readout_error=err,high_n=high,low_n=low,status=p.loc["depth_cycle","status"])
    if (p.status=="estimated").all():
        g=hi.to_numpy()[eligible].astype(float)
        d=natural(depth[eligible]);c=natural(cyc[eligible])
        for model,terms in (("depth",[d]),("depth_cycle",[d,c])):
            actual=fit(y[eligible],g,terms); expected=float(p.loc[model,"effect"])
            rec[model+"_difference"]=actual-expected
            assert abs(actual-expected)<1e-9
    else:
        assert p.effect.isna().all() and min(high,low)<100
    return rec

def sum_numpy(v):
    return np.sum(v,dtype=np.float64)

def main():
    roster=pd.read_csv(OUT/"roster.csv");d=pd.read_csv(OUT/"donor_effects.csv")
    cv=pd.read_csv(OUT/"coverage.csv");primary=cv.loc[cv.primary]
    audit=[]
    for s,f in roster.groupby("study"):
        selected=d.query("study==@s and geneset=='primary' and model=='depth_cycle' and status=='estimated'").sort_values("unit")
        targets={f.unit.min(),selected.unit.iloc[0]}
        for u in f[f.unit.isin(targets)].itertuples():
            audit.append(native_sentinel(u,primary[primary.study.eq(s)],d))
    p=pd.read_csv(OUT/"auc_pairs.csv");complete=p.dropna(subset=["effect"])
    assert np.isclose(spearmanr(complete.effect,complete.auc).statistic,pd.read_csv(OUT/"auc_summary.csv").rho.iloc[0])
    counts=pd.read_csv(OUT/"study_effects.csv")
    for row in counts.itertuples():
        a=d.query("study==@row.study and model==@row.model and geneset==@row.geneset")
        assert row.n_registered==len(a) and row.n_eligible==a.effect.count()
        assert np.isclose(row.mean,a.effect.sum()/a.effect.count())
    detection=[]
    for s,f in roster.groupby("study"):
        ids=set(cv.loc[cv.study.eq(s),"gene"])
        for u in f.itertuples():
            path=HIST/"cache"/u.unit/"feature_profiles.csv.gz"
            frozen=json.loads((path.parent/"profile.json").read_text())
            expected=next(t["sha256"] for t in frozen["files"] if t["path"].endswith("feature_profiles.csv.gz"))
            assert sha(path)==expected
            df=pd.read_csv(path,usecols=["gene","detected_cells","detection","mean_logCP10k"])
            df=df[df.gene.isin(ids)].copy()
            df["study"]=s;df["unit"]=u.unit
            detection.append(df)
    pd.concat(detection,ignore_index=True).to_csv(OUT/"coverage_detection.csv",index=False)
    write_json(OUT/"verification.json",dict(sentinel=audit,roster_count=len(roster),frozen_sources="fingerprints/axis/raw counts/group labels/cycle checks in input_audit.json",analysis="primary, full, common; both same-support models; all 12 study rows reconciled; AUC rank independently checked",scope="technical and numerical QA of limited exploration only",python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__))
if __name__=="__main__":
    main()

