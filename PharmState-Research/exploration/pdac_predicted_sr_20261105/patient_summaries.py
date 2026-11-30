from pathlib import Path
import sys,json,itertools,gzip
R=Path(__file__).resolve().parent;P=R.parents[2];D=P/'PharmState-Research/expression/GSE217956'
sys.path[:0]=[str(D/'.validation_deps'),str(D/'.scipy_compat')]
import numpy as np,pandas as pd
from scipy.stats import spearmanr,false_discovery_control
OUT=R/'summaries';OUT.mkdir(exist_ok=True);rng=np.random.default_rng(20261105)
sigs=json.loads((R/'assets/drug_signatures.json').read_text(encoding='utf-8'));primary={s['signature_id'] for s in sigs if s['primary_for_drug']}
def bh(a):
 a=np.asarray(a,float);o=np.full(a.shape,np.nan);ok=np.isfinite(a);o[ok]=false_discovery_control(a[ok]);return o
annotations=[];corr=[];agree=[];audit=[]
for folder in sorted((R/'by_PDO').iterdir()):
 if not folder.is_dir():continue
 a=pd.read_csv(folder/'cell_annotations.csv.gz').set_index('cell_id');pdo=a.pdo_id.iloc[0]
 assert a.index.is_unique and a.malignancy.eq('not_assessed').all()
 for field in ['lineage_evidence','relative_state']:
  for category,n in a[field].value_counts().items():annotations.append(dict(pdo_id=pdo,field=field,category=category,n_cells=int(n),fraction=n/len(a)))
 c=pd.read_csv(folder/'consensus_labels.csv.gz')
 agree.extend(c.groupby(['pdo_id','drug','agreement_label']).size().rename('n_cells').reset_index().to_dict('records'))
 labs=pd.read_csv(folder/'cell_prediction_labels.csv.gz');assert len(labs)==len(a)*46
 assert labs.groupby(['signature_id','method','tail_fraction']).size().eq(len(a)).all()
 m=pd.read_csv(folder/'pseudobulk_samples.csv');b=np.load(folder/'pseudobulk_counts.npy',mmap_mode='r');assert np.issubdtype(b.dtype,np.integer)
 q25=labs[labs.tail_fraction.eq(.25)]
 for (sig,method),z in q25.groupby(['signature_id','method']):
  z=z.set_index('cell_id');v=a.loc[z.index];finite=z.continuous_score.notna()
  for feature in ['n_counts','n_genes','cycle_program','EMT_program']:
   rho=spearmanr(z.loc[finite,'continuous_score'],v.loc[finite,feature]).statistic
   corr.append(dict(pdo_id=pdo,drug=z.drug.iloc[0],signature_id=sig,primary_signature=sig in primary,method=method,feature=feature,n_cells=int(finite.sum()),rho=float(rho)))
 # Independently verify strict labels and all finite cell accounting against each frozen quantile.
 for (sig,method,q),z in labs.groupby(['signature_id','method','tail_fraction']):
  finite=z.continuous_score.notna();v=z.loc[finite,'continuous_score'];lo,hi=np.quantile(v,[q,1-q],method='linear')
  if not z.predicted_label.eq('unclassifiable').any():
   assert (z.predicted_label.eq('pred_R')==(z.continuous_score<lo)).all()
   assert (z.predicted_label.eq('pred_S')==(z.continuous_score>hi)).all()
  assert z.loc[~finite,'predicted_label'].eq('not_scored').all()
 # Sum of pseudobulk raw counts must equal sum of selected cells' independently stored raw UMI totals.
 defs=pd.read_csv(folder/'contrast_definitions.csv').set_index('contrast_id')
 for row in m.itertuples():
  de=defs.loc[row.contrast_id]
  if de['method']=='consensus':
   zz=c[c.drug.eq(de.drug)];ids=zz.loc[zz.agreement_label.eq('consensus_'+row.group[-1]),'cell_id']
  else:
   zz=labs[labs.signature_id.eq(de.signature_id)&labs.method.eq(de['method'])&labs.tail_fraction.eq(de.tail_fraction)]
   ids=zz.loc[zz.predicted_label.eq(row.group),'cell_id']
  if de.stratum!='culture':ids=ids[a.loc[ids,'epithelial_relative_state'].to_numpy()==de.stratum]
  assert len(ids)==row.n_cells
  if row.n_cells:assert int(b[:,row.count_column].sum())==int(a.loc[ids,'n_counts'].sum())
 audit.append(dict(pdo_id=pdo,n_cells=len(a),label_rows=len(labs),pseudobulk_columns=b.shape[1],strict_groups_verified=True,pseudobulk_UMI_totals_verified=True))
 print('AUDIT',pdo,flush=True)
pd.DataFrame(annotations).to_csv(OUT/'annotation_counts.csv',index=False)
pd.DataFrame(corr).to_csv(OUT/'score_covariate_correlations.csv',index=False)
pd.DataFrame(agree).to_csv(OUT/'consensus_counts.csv',index=False)
(OUT/'label_count_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
g=pd.read_csv(R/'grouping_stability.csv');records=[]
for keys,a in g.groupby(['drug','signature_id','kind','comparison']):
 rec=dict(zip(['drug','signature_id','kind','comparison'],keys));rec['primary_signature']=keys[1] in primary
 for metric in ['rho','S_jaccard','R_jaccard']:
  v=a[metric].dropna();rec[metric+'_median']=v.median();rec[metric+'_min']=v.min();rec[metric+'_max']=v.max()
 rec['n_PDO']=len(a);records.append(rec)
pd.DataFrame(records).to_csv(OUT/'stability_summary.csv',index=False)
x=pd.read_csv(R/'cross_drug_overlap.csv');x.groupby(['drug_A','drug_B','method','group_A','group_B']).jaccard.agg(['median','min','max']).reset_index().to_csv(OUT/'cross_drug_overlap_summary.csv',index=False)
means=pd.read_csv(R/'program_group_means.csv');means=means.rename(columns={'program':'feature','mean':'value'});means['kind']='program'
comp=pd.read_csv(R/'state_composition.csv');complete=[]
for (drug,method,ct),a in comp.groupby(['drug','method','category_type']):
 categories=sorted(comp.loc[comp.category_type.eq(ct),'category'].unique())
 for (pdo,group),b in a.groupby(['pdo_id','group']):
  # Absent categories are observed zeros in the complete annotation, not missing expression values.
  for cat in categories:
   hit=b.loc[b.category.eq(cat),'fraction'];complete.append(dict(drug=drug,method=method,pdo_id=pdo,group=group,feature=ct+':'+cat,value=float(hit.iloc[0]) if len(hit) else 0.0,kind=ct))
wide=pd.concat([means[['pdo_id','drug','method','group','feature','value','kind']],pd.DataFrame(complete)],ignore_index=True).pivot(index=['pdo_id','drug','method','kind','feature'],columns='group',values='value').reset_index()
wide['S_minus_R']=wide.pred_S-wide.pred_R;wide.to_csv(OUT/'patient_paired_effects.csv',index=False)
stats=[]
for keys,a in wide.groupby(['drug','method','kind','feature']):
 v=a.S_minus_R.dropna().to_numpy();n=len(v);mu=v.mean();boot=v[rng.integers(0,n,size=(20000,n))].mean(axis=1);lo,hi=np.quantile(boot,[.025,.975]);signs=np.array(list(itertools.product([-1,1],repeat=n)),dtype=np.int8)
 null=(signs@v)/n;p=float((np.abs(null)>=abs(mu)-1e-14).mean());loo=(v.sum()-v)/(n-1)
 stats.append(dict(zip(['drug','method','kind','feature'],keys))|dict(n_PDO=n,mean_S_minus_R=mu,bootstrap_CI95_low=lo,bootstrap_CI95_high=hi,exact_two_sided_sign_flip_P=p,n_PDO_positive=int((v>0).sum()),n_PDO_negative=int((v<0).sum()),LOO_mean_min=loo.min(),LOO_mean_max=loo.max()))
s=pd.DataFrame(stats);s['BH_family_FDR']=s.groupby(['method','kind']).exact_two_sided_sign_flip_P.transform(bh);s.to_csv(OUT/'patient_effect_statistics.csv',index=False)
print('PATIENT_SUMMARIES_AND_AUDIT_COMPLETE',flush=True)
