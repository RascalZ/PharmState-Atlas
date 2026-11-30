"""Trace an actual figure replicate to matched donor averages, culture effects, and counts of native IDs."""
import argparse
from study import *
def trace(study,setid,donor=""):
    phase="primary" if study in PRIMARY else "extension"
    allsets=read(TAB/(phase+"_study_by_control.csv"))
    sel=allsets[allsets.dataset_id.eq(study)&allsets.set_id.eq(setid)]
    if len(sel)!=1:raise ValueError("Unknown study or planned set ID")
    r=roster(phase).set_index("unit_id",verify_integrity=True)
    u=read(TAB/(study+"_unit_controls.csv.gz"));u=u[u.set_id.eq(setid)].copy()
    dt=read(TAB/(phase+"_donor_by_control.csv.gz"));dt=dt[dt.dataset_id.eq(study)&dt.set_id.eq(setid)].copy()
    if donor:
        exact=donor if "::" in donor else study+"::"+donor
        u=u[u.donor_id.eq(exact)];dt=dt[dt.donor_id.eq(exact)]
        if u.empty:raise ValueError("Unknown donor for this study")
    u["native_fit_S"]=pd.Series(pd.NA,index=u.index,dtype="Int64");u["native_fit_R"]=pd.Series(pd.NA,index=u.index,dtype="Int64")
    for i,w in u.iterrows():
        if not (w.input_present and w.match_pass):continue
        q=r.loc[w.unit_id];s=ROOT/"scores/controls"/w.unit_id
        pos=(s/"set_ids.txt").read_text().splitlines().index(setid)
        mm=np.memmap(FIT/"controls"/w.unit_id/"support.bin",dtype="uint8",mode="r",offset=pos*int(q.n_registered),shape=(int(q.n_registered),))
        a=int((mm==4).sum());b=int((mm==3).sum());assert a==w.fit_S and b==w.fit_R
        u.loc[i,["native_fit_S","native_fit_R"]]=[a,b]
    v=u[u.paired_unit].groupby("donor_id").agg(control=("effect","mean"),real=("real_effect","mean"),S=("native_fit_S","sum"),R=("native_fit_R","sum"))
    f=dt[dt.control.notna()].set_index("donor_id").sort_index()
    assert set(v.index)==set(f.index)
    for a,b in (("control","control"),("real","real_same"),("S","control_same_S"),("R","control_same_R")):
        np.testing.assert_allclose(v[a].to_numpy(float),f[b].to_numpy(float),atol=1e-12,rtol=0)
    if not donor:
        np.testing.assert_allclose([v.control.mean(),v.real.mean()],[sel.control_mean.iloc[0],sel.real_same_mean.iloc[0]],atol=1e-12,rtol=0,equal_nan=True)
    cols=["dataset_id","donor_id","unit_id","set_id","match_pass","input_present","n_original_S","n_original_R","n_support_S","n_support_R",
          "native_fit_S","native_fit_R","real_fit_S","real_fit_R","real_effect","effect","paired_unit","status","reason"]
    return sel,dt,u[cols]
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("study");a.add_argument("set_id");a.add_argument("--donor",default="");v=a.parse_args()
    ss,dd,uu=trace(v.study,v.set_id,v.donor)
    print(ss[["dataset_id","set_id","n_paired_donors","real_same_mean","control_mean"]].to_string(index=False))
    print(dd[["donor_id","paired_units","real_same","control","control_same_S","control_same_R"]].to_string(index=False))
    print(uu.to_string(index=False))
