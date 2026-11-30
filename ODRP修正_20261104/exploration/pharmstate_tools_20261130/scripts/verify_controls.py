"""Independently re-evaluate the first eligible fixed and symmetric control at one donor per cohort."""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd

TASK=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(TASK/"case"))
from verify_case import natural, fit

bank=TASK.parent/"r3_irinotecan_matched_signature_controls_20261123"
membership=pd.read_csv(TASK/"controls/bank_membership.csv")
coeff=pd.read_csv(TASK/"controls/unit_reference.csv.gz")
available=pd.read_csv(TASK/"controls/paired_reference.csv")
actual=pd.read_csv(TASK/"case/donor_effects.csv")
coverage=pd.read_csv(TASK/"case/coverage.csv")
report=[]
for study,f in available[available.complete].groupby("study"):
    unit=actual[(actual.study==study)&(actual.status=="estimated")].unit.min()
    cell=pd.read_csv(TASK/"case/cells"/(unit+".csv.gz"))
    archive=bank/"scores/controls"/unit
    ids=(archive/"set_ids.txt").read_text().splitlines()
    z=np.load(TASK/"case/cells"/(unit+".npz"))
    genes=np.asarray(z["genes"]).astype(str)
    data=z["expression"]
    joint=np.memmap(archive/"joint.bin",dtype="u1",mode="r",shape=(len(ids),len(cell)))
    for subset in [f[f.overlap_n==0],f[f.overlap_n>0]]:
        sid=subset.sort_values("set_id").iloc[0].set_id
        overlapped=membership[(membership.study==study)&(membership.set_id==sid)].iloc[0].overlapping_genes
        removed=set(str(overlapped).split("|")) if pd.notna(overlapped) else set()
        symbols=set(coverage[(coverage.study==study)&coverage.primary].gene)-removed
        test_y=data[:,np.isin(genes,list(symbols))].mean(axis=1)
        want=coeff[(coeff.unit==unit)&(coeff.set_id==sid)].iloc[0]
        for col, group in (("real",cell.joint.to_numpy()),("control",joint[ids.index(sid)])):
            idx=np.isin(group,[1,2])
            for variable in [cell.D,cell.cycle164]:
                low_hi,high_hi=np.quantile(variable[group==2],[.05,.95])
                low_lo,high_lo=np.quantile(variable[group==1],[.05,.95])
                idx &= variable.between(max(low_hi,low_lo),min(high_hi,high_lo)).to_numpy()
            estimated=fit(test_y[idx],(group[idx]==2).astype(float),[natural(cell.D.to_numpy()[idx]),natural(cell.cycle164.to_numpy()[idx])])
            error=abs(estimated-want[col]); assert error<1e-9
            report.append(dict(study=study,unit=unit,set_id=sid,role=col,members=len(symbols),abs_error=error))
summary=pd.read_csv(TASK/"controls/reference_summary.csv")
for r in summary.itertuples():
    selected=available[(available.study==r.study)&available.complete]
    if r.reference=="fixed":
        selected=selected[selected.overlap_n==0]
    assert len(selected)==r.complete and int((selected.control>=selected.real).sum())==r.ge
(TASK/"audit/control_verification.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
print("Verified",len(report),"independent spline fits and all four complete-roster tallies.")

