from pathlib import Path
import sys,json
R=Path(__file__).resolve().parent;P=R.parents[2];D=P/'PharmState-Research/expression/GSE217956'
sys.path[:0]=[str(D/'.validation_deps'),str(D/'.scipy_compat')]
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control,spearmanr
S=R/'summaries';S.mkdir(exist_ok=True);F=R/'DE_FDR';F.mkdir(exist_ok=True)
cat=pd.read_csv(R/'DE/analysis_catalog.csv').fillna('');rows=[];pending=[]
for a in cat.to_dict('records'):
 path=R/'DE'/(a['analysis_id']+'.receipt.json');nt=R/'DE'/(a['analysis_id']+'.not_tested.json')
 if path.exists():a.update(json.loads(path.read_text()))
 elif nt.exists():a.update(json.loads(nt.read_text()))
 else:pending.append(a['analysis_id'])
 rows.append(a)
if pending:raise RuntimeError(f'{len(pending)} DE analyses still pending')
status=pd.DataFrame(rows);status.to_csv(S/'DE_status.csv',index=False);tested=status[status.status.eq('TESTED_EXPLORATORY')]
cache={};gene_summaries=[];support_cache={}
for family,group in tested.groupby('family'):
 tables=[];lengths=[]
 for a in group.itertuples():
  t=pd.read_csv(R/'DE'/(a.analysis_id+'.results.csv.gz'));tables.append((a,t));lengths.append(len(t))
 qs=false_discovery_control(np.concatenate([t.PValue.to_numpy() for a,t in tables]));offset=0
 for a,t in tables:
  t['pooled_family_FDR']=qs[offset:offset+len(t)];offset+=len(t);t['BH_family']=family
  if a.contrast_id not in support_cache:
   raw=pd.read_csv(R/'pseudobulk'/(a.contrast_id+'.counts.csv.gz'),index_col=0);sm=pd.read_csv(R/'pseudobulk'/(a.contrast_id+'.samples.csv'));assert raw.columns.tolist()==sm.sample_id.tolist()
   nz=raw.to_numpy()>0;either=[];both=[]
   for pdo in sm.pdo_id.unique():
    z=nz[:,sm.pdo_id.eq(pdo).to_numpy()];either.append(z.any(axis=1));both.append(z.all(axis=1))
   support_cache[a.contrast_id]=pd.DataFrame({'n_PDO_detected_either_group':np.sum(either,axis=0),'n_PDO_detected_both_groups':np.sum(both,axis=0)},index=raw.index)
  t=t.join(support_cache[a.contrast_id],on='gene');t['negative_F_numerical_boundary']=t.F.lt(0)
  t.to_csv(F/(a.analysis_id+'.csv.gz'),index=False,compression='gzip')
  cache[a.analysis_id]=t[['gene','logFC','FDR','pooled_family_FDR']].set_index('gene')
  cand=(t.pooled_family_FDR<.05)&(t.logFC.abs()>=.5)
  gene_summaries.append(dict(analysis_id=a.analysis_id,drug=a.drug,family=family,n_PDO=a.n_pairs,n_tested=len(t),n_pooled_FDR05=int((t.pooled_family_FDR<.05).sum()),n_pooled_FDR05_absLFC05=int(cand.sum()),n_candidates_outside_all11=int((cand&~t.any11_drug_signature_input).sum()),n_candidates_outside_own=int((cand&~t.own_drug_signature_input).sum())))
pd.DataFrame(gene_summaries).to_csv(S/'DE_gene_counts.csv',index=False)
allc=[];concordance=[];examples=[]
for a in tested[tested.family.eq('primary_U25')].itertuples():
 t=pd.read_csv(F/(a.analysis_id+'.csv.gz')).set_index('gene');t['drug']=a.drug
 refs=tested[tested.drug.eq(a.drug)&~tested.analysis_id.eq(a.analysis_id)]
 for b in refs.itertuples():
  r=cache[b.analysis_id];m=t[['logFC','pooled_family_FDR']].join(r[['logFC','pooled_family_FDR']],how='inner',lsuffix='_main',rsuffix='_ref')
  k=(m.pooled_family_FDR_main<.05)&(m.logFC_main.abs()>=.5)
  concordance.append(dict(drug=a.drug,analysis_id=b.analysis_id,family=b.family,n_common_genes=len(m),logFC_Spearman=spearmanr(m.logFC_main,m.logFC_ref).statistic,main_candidates_matched=int(k.sum()),main_candidate_direction_fraction=float((np.sign(m.loc[k,'logFC_main'])==np.sign(m.loc[k,'logFC_ref'])).mean()) if k.any() else np.nan))
  t[b.family+'__'+b.signature_id+'__logFC']=r.logFC.reindex(t.index)
 def same(family):
  hit=refs[refs.family.eq(family)]
  if not len(hit):
   t[family+'__available']=False
   return pd.Series(False,index=t.index)
  assert len(hit)==1
  values=cache[hit.analysis_id.iloc[0]].logFC.reindex(t.index)
  t[family+'__available']=values.notna()
  return values.notna()&(np.sign(values)==np.sign(t.logFC))
 t['main_candidate']=(t.pooled_family_FDR<.05)&(t.logFC.abs()>=.5)
 t['BCS25_same_direction']=same('primary_source_bcs_q25');t['U20_same_direction']=same('primary_source_ucell_signed_q20');t['U30_same_direction']=same('primary_source_ucell_signed_q30')
 t['outside_all11_stable_candidate']=t.main_candidate&~t.any11_drug_signature_input&t.BCS25_same_direction&t.U20_same_direction&t.U30_same_direction
 t['LOO_mean_direction_stable']=((t.leave_one_PDO_mean_min>0)&(t.paired_mean_logCPM_difference>0))|((t.leave_one_PDO_mean_max<0)&(t.paired_mean_logCPM_difference<0))
 for cov in ['mean_log_UMI','mean_n_genes','mean_cycle_program']:t['adjust_'+cov+'_same_direction']=same('technical_'+cov)
 t['all3_adjustment_directions_retained']=t[[c for c in t.columns if c.startswith('adjust_') and c.endswith('_same_direction')]].all(axis=1)
 t.reset_index().to_csv(S/(a.drug+'.all_gene_robustness.csv.gz'),index=False,compression='gzip')
 z=t[t.main_candidate].reset_index();allc.append(z)
 # Deterministic illustration: three strongest pooled FDR candidates per drug under the fixed outside-input/stability rule.
 ex=t[t.outside_all11_stable_candidate].sort_values(['pooled_family_FDR','logFC'],ascending=[True,False]).head(3).reset_index();examples.append(ex)
out=pd.concat(allc,ignore_index=True);out.to_csv(S/'all_main_candidates_with_robustness.csv.gz',index=False,compression='gzip');pd.concat(examples,ignore_index=True).to_csv(S/'illustrative_candidate_genes.csv',index=False)
out.groupby('drug').agg(main_candidates=('gene','size'),outside_all11_stable=('outside_all11_stable_candidate','sum'),all3_adjustment_directions_retained=('all3_adjustment_directions_retained','sum')).reset_index().to_csv(S/'candidate_counts.csv',index=False)
pd.DataFrame(concordance).to_csv(S/'contrast_vs_main_concordance.csv',index=False)
print('DE_SUMMARIES_COMPLETE',len(tested),flush=True)
