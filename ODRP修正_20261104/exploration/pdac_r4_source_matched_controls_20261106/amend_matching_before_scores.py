from common import *
import shutil
assert not (R/'execution_start.json').exists(),'No outcome-dependent matching amendment allowed'
arc=R/'protocol_archive/v1_1';arc.mkdir(parents=True,exist_ok=True)
for name in ['protocol.json','protocol_freeze.json','control_generation.json','freeze_controls.py','assets/control_signatures.json','assets/control_gene_mapping.csv.gz','assets/matching_strata.csv','tables/matching_balance.csv']:
 dest=arc/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(R/name,dest)
p=json.loads((R/'protocol.json').read_text());assert p['version']=='1.1';p['version']='1.2';p['frozen_utc']=now()
p['randomization']['families'][1]=dict(family='cycle_matched',quantile_bins_per_feature=5,features=['mean_logCP10k','detection_fraction','cycle_correlation'],n_strata_used=p['randomization']['families'][0]['n_strata_used'],coverage_categories='0 / 1-5 / 6-11 / 12 PDO with any counts',exclude_real_paclitaxel_genes=True,other9_signature_input_membership_exact=True,within_stratum='Same expression/detection strata as first family. For each original union-gene slot, randomly choose one of20 nearest currently-unused genes by Euclidean distance in standardized expression/detection/cycle-correlation covariates. Slot processing order randomized per draw. Preserve joint sign membership.')
p['randomization']['draws']+=' Stratum and slot iteration ordering explicitly sorted for seed reproducibility.'
p['randomization']['families'][0]['within_stratum']='Randomized slot order; choose uniformly among20 nearest unused candidates by squared standardized expression and detection differences plus mean squared per-PDO detection differences. No cycle-correlation feature in this family.'
p['randomization']['families'][1]['within_stratum']='Same nearest20 procedure as expression_matched, with an additional squared standardized cycle-correlation difference.'
p['amendment']='v1.2 before any randomized score: v1.1 basic-stratum controls failed the frozen expression and some per-PDO detection balance checks. Use nearest20 within strata for BOTH families, including per-PDO detection profiles; add cycle correlation only in cycle_matched. No acceptance thresholds changed. Archive v1.1; no group/DE/pathway outcome inspected.'
jsave(R/'protocol.json',p);jsave(R/'protocol_freeze.json',dict(utc=now(),sha256=sha(R/'protocol.json'),matching_features_sha256=sha(R/'assets/gene_matching_features.csv'),random_outcomes_observed=False,archive='protocol_archive/v1_1'))
a=pd.read_csv(R/'assets/gene_matching_features.csv');st=pd.read_csv(arc/'assets/matching_strata.csv');labels=st.expression_matched.to_numpy()
pd.DataFrame(dict(gene=a.gene,expression_matched=labels,cycle_matched=labels)).to_csv(R/'assets/matching_strata.csv',index=False)
rng=np.random.default_rng(2026110601);cols=['mean_logCP10k','detection_fraction','cycle_correlation'];std=a[cols].std();mat=(a[cols]/std).to_numpy();slots={k:np.flatnonzero((labels==k)&a.template_paclitaxel.to_numpy()) for k in sorted(set(labels[a.template_paclitaxel]))};pools={k:np.flatnonzero((labels==k)&~a.template_paclitaxel.to_numpy()) for k in slots}
dc=[c for c in a if c.startswith('detection_fraction__')];dmat=(a[dc]/a[dc].std()).to_numpy()
neighbors={}
for family in ['expression_matched','cycle_matched']:
 nf=2 if family=='expression_matched' else 3
 neighbors[family]={int(i):pool[np.argsort(((mat[pool,:nf]-mat[i,:nf])**2).sum(axis=1)+((dmat[pool]-dmat[i])**2).mean(axis=1),kind='stable')] for k,ids in slots.items() for i in ids for pool in [pools[k]]}
real=[s for s in json.loads((R/'assets/drug_signatures.json').read_text()) if s['measured_drug']=='paclitaxel'];native=set(a.gene);out=[dict(pair_id='real',family='real',replicate=0,signature_id=s['signature_id'],study=s['study'],up=[g for g in s['up'] if g in native],down=[g for g in s['down'] if g in native]) for s in real];mapping=[];balance=[]
for family in ['expression_matched','cycle_matched']:
 for rep in range(1,200):
  pair=f'{family}__{rep:03d}';mp={};used=np.zeros(len(a),bool)
  for k,idx in slots.items():
   for i in rng.permutation(idx):
    nn=neighbors[family][int(i)];candidates=nn[~used[nn]][:20];j=int(rng.choice(candidates));used[j]=True;mp[int(i)]=j
  assert len(set(mp.values()))==len(mp)==922
  for i,j in sorted(mp.items()):mapping.append(dict(pair_id=pair,original_gene=a.gene.iloc[i],random_gene=a.gene.iloc[j],stratum=labels[i],standardized_distance=float(np.linalg.norm(mat[i]-mat[j]))))
  for s in real:
   d=dict(pair_id=pair,family=family,replicate=rep,signature_id=s['signature_id'],study=s['study'])
   for arm in ['up','down']:
    idx=a.index[a.gene.isin(s[arm])].to_numpy();new=np.array([mp[int(i)] for i in idx]);d[arm]=a.gene.iloc[new].tolist()
    for feat in cols:balance.append(dict(pair_id=pair,family=family,signature_id=s['signature_id'],arm=arm,feature=feat,difference=float(a[feat].iloc[new].mean()-a[feat].iloc[idx].mean()),standardized_difference=float((a[feat].iloc[new].mean()-a[feat].iloc[idx].mean())/std[feat])))
    for feat in a.columns[a.columns.str.startswith('detection_fraction__')]:balance.append(dict(pair_id=pair,family=family,signature_id=s['signature_id'],arm=arm,feature=feat,difference=float(a[feat].iloc[new].mean()-a[feat].iloc[idx].mean()),standardized_difference=None))
   out.append(d)
jsave(R/'assets/control_signatures.json',out);pd.DataFrame(mapping).to_csv(R/'assets/control_gene_mapping.csv.gz',index=False,compression='gzip');bal=pd.DataFrame(balance);bal.to_csv(R/'tables/matching_balance.csv',index=False)
summ=[]
for (fam,feat),z in bal.groupby(['family','feature']):
 v=z.standardized_difference.abs().dropna();isstd=len(v)>0
 if not isstd:v=z.difference.abs()
 active=not(fam=='expression_matched' and feat=='cycle_correlation');med=float(v.median());q=float(v.quantile(.95));ok=med<=(.1 if isstd else .03) and q<=(.25 if isstd else .08)
 summ.append(dict(family=fam,feature=feat,metric='absolute_standardized_mean_difference' if isstd else 'absolute_detection_fraction_difference',median=med,p95=q,is_acceptance_feature=active,passes=ok))
summary=pd.DataFrame(summ);summary.to_csv(R/'tables/matching_balance_summary.csv',index=False)
jsave(R/'control_generation.json',dict(utc=now(),protocol_sha256=sha(R/'protocol.json'),n_pairs=399,n_signatures=len(out),n_contrasts=1596,plans=p['randomization']['families'],generation_seed=2026110601,gene_mapping_sha256=sha(R/'assets/control_gene_mapping.csv.gz'),control_signatures_sha256=sha(R/'assets/control_signatures.json'),matching_balance_pass=bool(summary.loc[summary.is_acceptance_feature,'passes'].all())))
event('matching_amendment_before_random_scores','completed',['statistical-analysis'],['protocol_archive/v1','assets/gene_matching_features.csv'],['protocol.json','protocol_freeze.json','assets/control_signatures.json','tables/matching_balance_summary.csv'],p['amendment'])
print(summary.to_string(index=False));print('GENERATED_V1_2_BEFORE_RANDOM_SCORES',flush=True)
