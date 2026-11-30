"""Check the complete original native per-method labels, joint depth-support IDs and unrounded coefficients."""
from study import *
import argparse
def replay(phase):
    m=roster(phase)
    old=read(PREV/"support/depth_supported_cells.csv.gz")
    old=old[(old.model=="M1")&(old.comparison=="both")]
    ou=read(PREV/"tables/unit_effects.csv");ou=ou[ou.comparison.eq("both")].set_index("unit_id",verify_integrity=True)
    rows=[]
    for u in m.itertuples():
        f=read(FIT/"real"/u.unit_id/"unit_effects.csv").iloc[0];v=ou.loc[u.unit_id]
        if pd.notna(f.effect) or pd.notna(v.effect164):
            assert np.isfinite(f.effect) and np.isfinite(v.effect164) and abs(f.effect-v.effect164)<1e-12,(u.unit_id,f.effect,v.effect164)
        assert (f.fit_S,f.fit_R)==(v.fit_S,v.fit_R)
        if u.input_present:
            d=case(u);src=ROOT/"scores/real"/u.unit_id
            sc=load(src/"score.json")["original_comparison"];assert sc["ucell_signed_unequal_labels"]==sc["bcs_unequal_labels"]==0
            original_joint=np.fromfile(src/"joint.bin","uint8")
            raw=np.select([d[SIG+"__ucell_signed__label"].eq(tag)&d[SIG+"__bcs__label"].eq(tag) for tag in ("pred_R","pred_S")],[1,2],default=0)
            assert np.array_equal(raw,original_joint)
            model=np.fromfile(FIT/"real"/u.unit_id/"support.bin","uint8");o=old[old.unit_id.eq(u.unit_id)&old.used_in_fit]
            for k,arm in [(3,"R"),(4,"S")]:
                assert set(d.cell_id[model==k])==set(o.loc[o.arm.eq(arm),"cell_id"])
        else:sc={}
        rows.append(dict(dataset_id=u.dataset_id,unit_id=u.unit_id,donor_id=u.donor_id,status=f.status,reason=f.reason,
                         n_registered=u.n_registered,raw_S=f.n_original_S,raw_R=f.n_original_R,fit_S=f.fit_S,fit_R=f.fit_R,
                         true_effect=f.effect,previous_unrounded=v.effect164,error=f.effect-v.effect164,
                         input_present=u.input_present,model_IDs_match=u.input_present,**sc))
    table=pd.DataFrame(rows);write(TAB/(phase+"_real_replay.csv"),table)
    if phase=="primary":
        for st,n,pos,S,R,mean in zip(PRIMARY,[9,12],[8,12],[6543,6968],[6518,7042],[.0878,.1771]):
            z=table[table.dataset_id.eq(st)]
            assert len(z)==n and z.true_effect.gt(0).sum()==pos and z.fit_S.sum()==S and z.fit_R.sum()==R and round(z.true_effect.mean(),4)==mean
    save(CHK/(phase+"_real_replay.json"),{"time":now(),"status":"PASS","positions":len(table),"fits":int(table.true_effect.notna().sum()),
               "max_abs_error":float(table.error.abs().max()),"files":[ack(TAB/(phase+"_real_replay.csv"))]})
    event(phase+"_real_checked","Reproduced original score labels, joint per-cell native IDs, fitted S/R counts and unrounded M1 coefficients.")
    print(table.groupby("dataset_id").agg(evaluable=("true_effect","count"),mean=("true_effect","mean"),S=("fit_S","sum"),R=("fit_R","sum")).to_string())
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("phase");replay(a.parse_args().phase)
