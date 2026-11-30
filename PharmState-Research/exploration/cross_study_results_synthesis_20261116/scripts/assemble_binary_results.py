from __future__ import annotations
import json, os, hashlib
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import pandas as pd
from scipy.special import expit

ROOT=Path(__file__).resolve().parents[1];os.chdir(ROOT)
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
 return h.hexdigest()

prior=pd.read_csv('inputs/previous_events.csv')
rec=pd.read_csv('checks/event_reconstruction_64.csv')
sep=pd.read_csv('checks/separation_64.csv')
fit=pd.read_csv('checks/glm_fit_64.csv')
coefs=pd.read_csv('checks/glm_coefficients.csv')
for x in (prior,rec,sep,fit):assert len(x)==64
keys=['dataset_id','unit_id','donor_id','method','variant']
assert not prior.duplicated(keys).any() and not rec.case_id.duplicated().any()
df=prior.merge(rec[keys+['case_id','reconstruction_status','threshold_mode','threshold_max_abs_delta','design_rank','n_design_columns','reason','case_file']],on=keys,validate='one_to_one',suffixes=('','_reconstruction'))
df=df.merge(sep.drop(columns=['reconstruction_status']),on='case_id',validate='one_to_one')
df=df.merge(fit.drop(columns=keys+['n_S','n_R','n_event_S','n_event_R','prior_status','reconstruction_status','separation']),on='case_id',validate='one_to_one')
assert len(df)==64
results=[];cols=['(Intercept)','G','D1','D2','D3','C1','C2','C3']
for r in df[df.fit_status=='ESTIMABLE'].itertuples(index=False):
 case=pd.read_csv(r.case_file);beta=coefs.loc[coefs.case_id==r.case_id,cols]
 assert len(beta)==1 and sha(r.case_file)==r.case_sha256
 x=case[cols].to_numpy(dtype=float);b=beta.to_numpy(dtype=float).ravel();x1=x.copy();x0=x.copy();x1[:,1]=1;x0[:,1]=0
 ps=expit(x1@b);pr=expit(x0@b)
 err=max(abs(ps.mean()-r.standardized_p_S),abs(pr.mean()-r.standardized_p_R),abs((ps-pr).mean()-r.standardized_difference))
 assert err<1e-10,(r.case_id,err)
 assert abs((r.n_event_S/r.n_S-r.n_event_R/r.n_R)-r.raw_S_minus_R)<1e-12
 results.append({'case_id':r.case_id,'max_abs_error':err,'case_sha256':r.case_sha256})
assert len(results)==54
pd.DataFrame(results).to_csv('checks/independent_standardization_check.csv',index=False)
Path('checks/independent_standardization_receipt.json').write_text(json.dumps({'n_checked':len(results),'max_abs_error':max(z['max_abs_error'] for z in results),'method':'independently recompute from saved R coefficients and identical design using scipy.special.expit','case_hash_matches':True,'no_model_refit':True},indent=2)+'\n',encoding='utf-8')
assert df.loc[df.fit_status=='ESTIMABLE','conditional_M2'].notna().all()
df.to_csv('tables/共现二元模型_64项逐供者结果及诊断.csv',index=False,encoding='utf-8-sig',float_format='%.15g')
paired=df[(df.fit_status=='ESTIMABLE')&df.conditional_M2.notna()].copy()
paired['linear_new_same_sign']=np.sign(paired.conditional_M2)==np.sign(paired.standardized_difference)
paired['raw_new_same_sign']=np.sign(paired.raw_S_minus_R)==np.sign(paired.standardized_difference)
paired.to_csv('tables/共现二元模型_同供者逐项对照.csv',index=False,encoding='utf-8-sig',float_format='%.15g')
rows=[]
for (study,method,variant),g in df.groupby(['dataset_id','method','variant'],sort=True):
 q=g[(g.fit_status=='ESTIMABLE')&g.conditional_M2.notna()].copy()
 row={'dataset_id':study,'method':method,'variant':variant,'n_planned':len(g),'n_observed':int(g.raw_S_minus_R.notna().sum()),'n_paired':len(q),'n_HOLD_prior_support':int((g.fit_status=='HOLD_PRIOR_SUPPORT').sum()),'n_HOLD_prior_zero_event':int((g.fit_status=='HOLD_PRIOR_ZERO_EVENT').sum()),'n_HOLD_other':int((~g.fit_status.isin(['ESTIMABLE','HOLD_PRIOR_SUPPORT','HOLD_PRIOR_ZERO_EVENT'])).sum()),'paired_donors':' | '.join(q.donor_id.astype(str))}
 for label,col in [('raw','raw_S_minus_R'),('linear','conditional_M2'),('logit','standardized_difference')]:
  v=q[col];row.update({f'{label}_mean':v.mean(),f'{label}_min':v.min(),f'{label}_max':v.max(),f'{label}_positive':int((v>0).sum()),f'{label}_negative':int((v<0).sum()),f'{label}_zero':int((v==0).sum())})
 row['linear_logit_same_sign']=int((np.sign(q.conditional_M2)==np.sign(q.standardized_difference)).sum());row['raw_logit_same_sign']=int((np.sign(q.raw_S_minus_R)==np.sign(q.standardized_difference)).sum());rows.append(row)
summary=pd.DataFrame(rows);assert len(summary)==8 and summary.n_paired.sum()==54
summary.to_csv('tables/共现二元模型_同供者汇总.csv',index=False,encoding='utf-8-sig',float_format='%.15g')
wide=paired.pivot(index=['dataset_id','method','unit_id','donor_id'],columns='variant',values='standardized_difference').dropna().reset_index()
wide.to_csv('tables/两程序版本_相同供者二元模型逐项.csv',index=False,encoding='utf-8-sig',float_format='%.15g')
version_rows=[]
for (study,method),g in wide.groupby(['dataset_id','method'],sort=True):
 version_rows.append({'dataset_id':study,'method':method,'n_matched_donors':len(g),'donor_ids':' | '.join(g.donor_id),'full_mean':g.fixed_full.mean(),'full_min':g.fixed_full.min(),'full_max':g.fixed_full.max(),'reduced_mean':g.exclusive3_remove_all11.mean(),'reduced_min':g.exclusive3_remove_all11.min(),'reduced_max':g.exclusive3_remove_all11.max(),'reduced_positive':int((g.exclusive3_remove_all11>0).sum()),'reduced_negative':int((g.exclusive3_remove_all11<0).sum()),'reduced_zero':int((g.exclusive3_remove_all11==0).sum())})
pd.DataFrame(version_rows).to_csv('tables/两程序版本_相同供者二元模型汇总.csv',index=False,encoding='utf-8-sig',float_format='%.15g')
Path('checks/assembly_receipt.json').write_text(json.dumps({'utc':datetime.now(timezone.utc).isoformat(),'n_planned':len(df),'n_paired':len(paired),'n_summary':len(summary),'fit_status_counts':df.fit_status.value_counts().to_dict(),'all_paired_donor_equal_weight':True,'cross_study_pooling':False,'protocol_sha256':json.loads(Path('checks/binary_freeze_receipt.json').read_text())['protocol_sha256']},indent=2)+'\n',encoding='utf-8')
print(summary.drop(columns='paired_donors').to_string(index=False),flush=True)
print('\nP100',df[df.unit_id=='p100'][['method','variant','raw_S_minus_R','conditional_M2','standardized_difference','fit_status']].to_string(index=False),flush=True)
