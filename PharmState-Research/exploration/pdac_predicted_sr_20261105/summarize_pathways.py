from pathlib import Path
import sys
R=Path(__file__).resolve().parent;P=R.parents[2];D=P/'PharmState-Research/expression/GSE217956';sys.path[:0]=[str(D/'.validation_deps'),str(D/'.scipy_compat')]
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control
status=pd.read_csv(R/'summaries/DE_status.csv');tested=status[status.status.eq('TESTED_EXPLORATORY')];tables=[]
for a in tested.itertuples():
 for mode in ['full','remove_all11_inputs']:
  path=R/'pathways'/(a.analysis_id+'__'+mode+'.csv');assert path.exists(),path
  tables.append(pd.read_csv(path))
t=pd.concat(tables,ignore_index=True)
def bh(a):
 z=np.asarray(a,float);out=np.full(len(z),np.nan);ok=np.isfinite(z);out[ok]=false_discovery_control(z[ok]);return out
t['pooled_family_FDR']=t.groupby(['family','mode']).pval.transform(bh)
t['numerical_status']=np.where(t.pval.notna(),'tested','not_estimable_fgsea');t.to_csv(R/'summaries/all_pathways.csv.gz',index=False,compression='gzip')
t[t.family.eq('primary_U25')].to_csv(R/'summaries/main_pathways.csv',index=False)
summary=t.groupby(['drug','family','mode','analysis_id']).agg(n_pathways=('pathway','size'),n_finite_P=('pval','count'),n_pooled_FDR05=('pooled_family_FDR',lambda a:(a<.05).sum())).reset_index();summary.to_csv(R/'summaries/pathway_counts.csv',index=False)
main=t[t.family.eq('primary_U25')];wide=main.pivot(index=['drug','pathway'],columns='mode',values=['NES','pooled_family_FDR','size','leading_edge_all11_input_count']);wide.columns=['__'.join(c) for c in wide.columns];wide=wide.reset_index();wide['both_universes_FDR05']=(wide['pooled_family_FDR__full']<.05)&(wide['pooled_family_FDR__remove_all11_inputs']<.05);wide['same_NES_direction']=np.sign(wide['NES__full'])==np.sign(wide['NES__remove_all11_inputs']);wide.to_csv(R/'summaries/pathway_input_overlap_sensitivity.csv',index=False)
ref=[]
for (drug,mode),a in main.groupby(['drug','mode']):
 for (id,family),b in t[t.drug.eq(drug)&t['mode'].eq(mode)&~t.family.eq('primary_U25')].groupby(['analysis_id','family']):
  m=a[['pathway','NES','pooled_family_FDR']].merge(b[['pathway','NES','pooled_family_FDR']],on='pathway',suffixes=('_main','_ref'));m['drug']=drug;m['mode']=mode;m['reference_family']=family;m['reference_analysis_id']=id;m['same_direction']=np.sign(m.NES_main)==np.sign(m.NES_ref);ref.append(m)
pd.concat(ref,ignore_index=True).to_csv(R/'summaries/pathway_all_reference_comparisons.csv.gz',index=False,compression='gzip')
print('PATHWAY_SUMMARIES_COMPLETE',len(t),flush=True)
