from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parent;P=R.parents[2];DEP=P/'PharmState-Research/expression/GSE217956'
sys.path.insert(0,str(DEP/'.validation_deps'));sys.path.insert(0,str(DEP/'.scipy_compat'))
import numpy as np,pandas as pd
from scipy.stats import rankdata
sigs=json.loads((R/'signatures.json').read_text(encoding='utf-8'))
author=pd.read_csv(R/'author_bcs_fixture.csv',index_col=0)
meta=pd.read_csv(P/'NEW/data/benchmark_candidates/PDAC_Krieger2021/derived_v2/pilot12_metadata.csv')
u_errors=[];b_errors=[];nan_equal=[]
for sid in meta.source_id:
    f=R/'inputs'/sid;x=pd.read_csv(f/'fixture_counts.csv',index_col=0)
    scores=pd.read_csv(f/'cell_scores.csv.gz');actual=scores[scores.cell_id.isin(x.columns)].set_index(['signature_id','cell_id'])
    ranks=np.minimum(rankdata(-x.to_numpy(),axis=0,method='average'),1500)
    for s in sigs:
        for arm in ('up','down'):
            idx=x.index.get_indexer([g for g in s[arm] if g in x.index]);n=len(idx)
            independent=1-(ranks[idx].sum(axis=0)-n*(n+1)/2)/(n*1500-n*(n+1)/2)
            official=actual.loc[s['signature_id']].loc[x.columns,'ucell_'+arm].to_numpy()
            u_errors.extend(np.abs(independent-official).tolist())
        expected=author.loc[s['signature_id'],x.columns].to_numpy(float)
        own=actual.loc[s['signature_id']].loc[x.columns,'bcs'].to_numpy(float)
        nan_equal.extend((np.isnan(expected)==np.isnan(own)).tolist())
        b_errors.extend(np.abs(expected[np.isfinite(expected)]-own[np.isfinite(expected)]).tolist())
check={'status':'PASS' if max(u_errors)<1e-12 and max(b_errors)<1e-9 and all(nan_equal) else 'FAIL','UCell_official_vs_independent_rank_formula_max_abs_error':max(u_errors),'Beyondcell_author_bcScore_vs_implementation_max_abs_error':max(b_errors),'Beyondcell_missing_masks_equal':all(nan_equal),'n_fixture_cells':36,'n_signatures':11,'n_UCell_arm_values':len(u_errors),'n_BCS_finite_values':len(b_errors),'scientific_efficacy_validated_by_this_check':False}
(R/'algorithm_crosscheck.json').write_text(json.dumps(check,indent=2),encoding='utf-8')
print(json.dumps(check,indent=2));assert check['status']=='PASS'
