"""Donor-only summaries, fixed BH families, paired sensitivity, no raw-model refits."""
from common import *
import itertools
cfg=frozen();budget();assert json.loads((R/'checks/fit_process.json').read_text())['returncode']==0
U=pd.concat([pd.read_csv(p) for p in sorted((R/'models').glob('*.csv'))],ignore_index=True)
U['drug']=U.signature_id.map(lambda s:SIGS[s][0]);U['signature_source']=U.signature_id.map(lambda s:SIGS[s][1]);assert not U.duplicated(['unit_id']+KEY[2:]).any()
U.to_csv(R/'逐单位模型效应.csv',index=False,encoding='utf-8-sig');U.to_csv(R/'tables/unit_effects.csv',index=False)
S=pd.read_csv(R/'tables/support_preflight.csv');S.to_csv(R/'条件比较资格与支持表.csv',index=False,encoding='utf-8-sig')
old=pd.read_csv(OLD/'tables/unit_effects_all_planned.csv');a=U[(U.cohort=='all')&(U.model=='M0_full')];o=old[old.is_main&(old.version=='common_raw4')&old.signature_id.isin(SIGS)]
compare=a.merge(o,on=['unit_id','signature_id','method','program','version'],suffixes=('_new','_old'),validate='one_to_one')
assert len(compare)==len(a);assert np.array_equal(np.isfinite(compare.effect),np.isfinite(compare.S_minus_R));err=float(np.nanmax(np.abs(compare.effect-compare.S_minus_R)));assert err<1e-10
save(R/'checks/M0_prior_reproduction.json',{'rows':len(compare),'max_abs_error':err,'no_prior_statistics_changed':True})

def estimate(v,key,p_allowed=True):
 v=np.asarray(v,float);n=len(v);mu=float(v.mean()) if n else np.nan
 out={'mean_effect':mu,'donor_min':float(v.min()) if n else np.nan,'donor_max':float(v.max()) if n else np.nan,'n_positive':int(sum(v>0)),'n_negative':int(sum(v<0)),'direction_support':int(sum(v*np.sign(mu)>0)) if n else 0,'CI95_low':np.nan,'CI95_high':np.nan,'exact_sign_flip_p':np.nan}
 if n>=6 and key[0] in cfg['statistics']['main_studies']:
  seed=20261110+int(hashlib.sha256('|'.join(map(str,key)).encode()).hexdigest()[:8],16);rng=np.random.default_rng(seed);boot=v[rng.integers(0,n,size=(20000,n))].mean(axis=1);out['CI95_low'],out['CI95_high']=np.quantile(boot,[.025,.975])
  if p_allowed:
   signs=np.array(list(itertools.product([-1,1],repeat=n)),dtype=np.int8);out['exact_sign_flip_p']=float(np.mean(abs(signs@v/n)>=abs(mu)-1e-14))
 return out
donors=[]
for keys,g in U.groupby(KEY+['donor_id'],sort=True,dropna=False):
 z=dict(zip(KEY+['donor_id'],keys));good=g[g.status.eq('eligible_support')&np.isfinite(g.effect)]
 donors.append(z|{'effect':float(good.effect.mean()) if len(good) else np.nan,'n_planned_units':len(g),'n_eligible_units':len(good),'n_S':int(good.n_support_S.sum()),'n_R':int(good.n_support_R.sum()),'unit_ids':';'.join(good.unit_id),'unit_min':float(good.effect.min()) if len(good) else np.nan,'unit_max':float(good.effect.max()) if len(good) else np.nan,'excluded_reasons':';'.join(x.unit_id+':'+str(x.reason) for x in g[~np.isfinite(g.effect)].itertuples())})
D=pd.DataFrame(donors);D.to_csv(R/'逐供者效应.csv',index=False,encoding='utf-8-sig');D.to_csv(R/'tables/donor_effects.csv',index=False)
def family(z):
 if z['model'] not in ['M1','M2']:return 'paired_descriptive'
 if z['cohort']=='author_malignant':return 'GBM173_malignant'
 if z['version']==VERSIONS[1]:return 'M2_no_input'
 if z['model']=='M1':return 'M1_technical'
 return 'M2_UCell' if z['method']=='ucell_signed' else 'M2_Beyondcell'
evidence=[]
for keys,g in D.groupby(KEY,sort=True,dropna=False):
 z=dict(zip(KEY,keys));v=g.effect.dropna().to_numpy();fam=family(z);est=estimate(v,keys,p_allowed=fam!='paired_descriptive');n=len(v)
 evidence.append(z|{'drug':SIGS[z['signature_id']][0],'signature_source':SIGS[z['signature_id']][1],'n_planned_donors':len(g),'n_eligible_donors':n,'n_planned_units':int(g.n_planned_units.sum()),'n_eligible_units':int(g.n_eligible_units.sum()),'n_S':int(g.n_S.sum()),'n_R':int(g.n_R.sum()),**est,'family':fam,'family_slots':cfg['families'].get(fam,np.nan),'q':np.nan,'inference_status':'HOLD' if not n else ('donor_inference' if np.isfinite(est['exact_sign_flip_p']) else 'descriptive_only'),'missing_or_excluded_reasons':';'.join(str(x) for x in g.excluded_reasons if str(x) not in ['','nan']),'interval_unit':'independent donor mean; no cell interval','interpretation':'conditional expression association, not causal decomposition, drug response or cancer causality','old_24_candidate_result':'0/24 unchanged'})
E=pd.DataFrame(evidence)
for fam,n in cfg['families'].items():
 ix=E.index[E.family==fam];assert len(ix)==n,(fam,len(ix),n);p=E.loc[ix,'exact_sign_flip_p'].to_numpy();pp=np.where(np.isfinite(p),p,1);order=np.argsort(pp,kind='stable');adj=np.minimum.accumulate((pp[order]*n/np.arange(1,n+1))[::-1])[::-1].clip(0,1);q=np.empty(n);q[order]=adj;E.loc[ix,'q']=np.where(np.isfinite(p),q,np.nan)
E.to_csv(R/'完整条件关联证据表.csv',index=False,encoding='utf-8-sig');E.to_csv(R/'tables/evidence.csv',index=False)

# Pair on identical unit IDs first, then equal-weight donors; never compare changed donor pools as adjustment.
PAIRKEY=['dataset_id','stratum','signature_id','method','program']
pair_rows=[];paired_donors=[];paired_units=[]
def pair_summary(base,kind,va,ca,ma,vb,cb,mb):
 def choose(ver,cohort,mod):
  a=U[(U.version==ver)&(U.cohort==cohort)&(U.model==mod)]
  for k,v in base.items():a=a[a[k]==v]
  return a[np.isfinite(a.effect)].copy()
 a=choose(va,ca,ma);b=choose(vb,cb,mb);m=a.merge(b,on=['unit_id','donor_id'],suffixes=('_A','_B'),validate='one_to_one');pid='|'.join(map(str,[kind,*base.values(),va,ca,ma,vb,cb,mb]))
 ds=[]
 for donor,g in m.groupby('donor_id',sort=True):
  rec=base|{'pair_id':pid,'comparison':kind,'donor_id':donor,'A_mean':float(g.effect_A.mean()),'B_mean':float(g.effect_B.mean()),'delta_B_minus_A':float((g.effect_B-g.effect_A).mean()),'n_common_units':len(g),'n_S_A':int(g.n_support_S_A.sum()),'n_R_A':int(g.n_support_R_A.sum()),'n_S_B':int(g.n_support_S_B.sum()),'n_R_B':int(g.n_support_R_B.sum()),'unit_ids':';'.join(g.unit_id)};ds.append(rec);paired_donors.append(rec)
 for rr in m.itertuples():paired_units.append(base|{'pair_id':pid,'comparison':kind,'unit_id':rr.unit_id,'donor_id':rr.donor_id,'A_effect':rr.effect_A,'B_effect':rr.effect_B,'delta_B_minus_A':rr.effect_B-rr.effect_A})
 n=len(ds);d=pd.DataFrame(ds);out=base|{'pair_id':pid,'comparison':kind,'A_version':va,'A_cohort':ca,'A_model':ma,'B_version':vb,'B_cohort':cb,'B_model':mb,'A_all_eligible_units':len(a),'B_all_eligible_units':len(b),'A_all_eligible_donors':a.donor_id.nunique(),'B_all_eligible_donors':b.donor_id.nunique(),'n_common_units':len(m),'n_common_donors':n,'A_common_mean':float(d.A_mean.mean()) if n else np.nan,'B_common_mean':float(d.B_mean.mean()) if n else np.nan,'delta_B_minus_A':float(d.delta_B_minus_A.mean()) if n else np.nan,'A_CI95_low':np.nan,'A_CI95_high':np.nan,'B_CI95_low':np.nan,'B_CI95_high':np.nan,'delta_CI95_low':np.nan,'delta_CI95_high':np.nan,'n_S_A':int(d.n_S_A.sum()) if n else 0,'n_R_A':int(d.n_R_A.sum()) if n else 0,'n_S_B':int(d.n_S_B.sum()) if n else 0,'n_R_B':int(d.n_R_B.sum()) if n else 0,'status':'HOLD_no_common_units' if not n else ('paired_donor_interval' if n>=6 and base['dataset_id'] in cfg['statistics']['main_studies'] else 'descriptive_small_n'),'P_q':'not computed; paired interpretation only'}
 if n>=6 and base['dataset_id'] in cfg['statistics']['main_studies']:
  seed=20261110+int(hashlib.sha256(pid.encode()).hexdigest()[:8],16);rng=np.random.default_rng(seed);ids=rng.integers(0,n,(20000,n))
  for label,col in [('A','A_mean'),('B','B_mean'),('delta','delta_B_minus_A')]:out[label+'_CI95_low'],out[label+'_CI95_high']=np.quantile(d[col].to_numpy()[ids].mean(axis=1),[.025,.975])
 pair_rows.append(out)
for keys,g in U.groupby(PAIRKEY,sort=True):
 base=dict(zip(PAIRKEY,keys));pr=base['program'];ds=base['dataset_id']
 for co in ['all']+(['author_malignant'] if ds=='GSE173278' else []):
  v=VERSIONS[0]
  for kind,ma,mb in [('support_selection_M1','M0_full','M0_on_M1'),('depth_adjustment_M1','M0_on_M1','M1')]:pair_summary(base,kind,v,co,ma,v,co,mb)
  if pr!='cycle_program':
   for kind,ma,mb in [('support_selection_M2','M0_full','M0_on_M2'),('depth_on_M2_cells','M0_on_M2','M1_on_M2'),('cycle_increment','M1_on_M2','M2'),('total_adjustment_M2','M0_on_M2','M2')]:pair_summary(base,kind,v,co,ma,v,co,mb)
 if pr!='cycle_program':
  pair_summary(base,'total_adjustment_no_input',VERSIONS[1],'all','M0_on_M2',VERSIONS[1],'all','M2')
  pair_summary(base,'input_removal',VERSIONS[0],'all','M2',VERSIONS[1],'all','M2')
 if ds=='GSE173278':
  for mod in ['M0_full','M1']+(['M2'] if pr!='cycle_program' else []):pair_summary(base,'composition',VERSIONS[0],'all',mod,VERSIONS[0],'author_malignant',mod)
PA=pd.DataFrame(pair_rows);PD=pd.DataFrame(paired_donors);PU=pd.DataFrame(paired_units)
PA.to_csv(R/'同单位供者配对对照.csv',index=False,encoding='utf-8-sig');PA.to_csv(R/'tables/paired_summaries.csv',index=False);PD.to_csv(R/'tables/paired_donors.csv',index=False);PU.to_csv(R/'tables/paired_units.csv',index=False)
PA[PA.comparison=='composition'].to_csv(R/'组成敏感性.csv',index=False,encoding='utf-8-sig');PA[PA.comparison=='input_removal'].to_csv(R/'去输入敏感性.csv',index=False,encoding='utf-8-sig')
loo=[]
for keys,g in D[D.dataset_id.isin(cfg['statistics']['main_studies'])].groupby(KEY,sort=True):
 a=g[np.isfinite(g.effect)];n=len(a)
 if n<2:continue
 for x in a.itertuples():
  v=a[a.donor_id!=x.donor_id].effect;mu=float(v.mean());full=float(a.effect.mean());loo.append(dict(zip(KEY,keys))|{'omitted_donor':x.donor_id,'n_full':n,'n_remaining':n-1,'full_mean':full,'leave_one_mean':mu,'same_sign':bool(np.sign(mu)==np.sign(full)),'interpretation':'summary sensitivity only, no new fitted model or independent replication'})
LO=pd.DataFrame(loo);LO.to_csv(R/'供者留一汇总.csv',index=False,encoding='utf-8-sig')

def get(ds,sig,pr,m='ucell_signed',v=VERSIONS[0],co='all',mod='M2'):
 a=E[(E.dataset_id==ds)&(E.signature_id==sig)&(E.program==pr)&(E.method==m)&(E.version==v)&(E.cohort==co)&(E.model==mod)];assert len(a)==1;return a.iloc[0]
quals=[]
for sig,pr in itertools.product(SIGS,PROGRAMS[1:]):
 main=[get(ds,sig,pr) for ds in cfg['statistics']['main_studies']];reasons=[]
 if any(x.n_eligible_donors<6 for x in main):reasons.append('main_donor_n_lt6')
 if any(not(np.isfinite(x.CI95_low) and x.CI95_low*x.CI95_high>0) for x in main):reasons.append('main_CI_missing_or_crosses_zero')
 if any(not(np.isfinite(x.q) and x.q<=.05) for x in main):reasons.append('main_fixed36_q_not_passed')
 signs=[np.sign(x.mean_effect) for x in main]
 if not all(np.isfinite(signs)) or signs[0]!=signs[1] or signs[0]==0:reasons.append('main_direction_discordant_or_missing')
 for ds in cfg['statistics']['main_studies']:
  l=LO[(LO.dataset_id==ds)&(LO.signature_id==sig)&(LO.program==pr)&(LO.method=='ucell_signed')&(LO.version==VERSIONS[0])&(LO.cohort=='all')&(LO.model=='M2')]
  if l.empty or not l.same_sign.all():reasons.append(ds+':LOO_missing_or_flip')
 sensitivity=[]
 for ds in cfg['statistics']['main_studies']:
  for m,v,co in [('bcs',VERSIONS[0],'all'),('ucell_signed',VERSIONS[1],'all'),('bcs',VERSIONS[1],'all')]+([('ucell_signed',VERSIONS[0],'author_malignant'),('bcs',VERSIONS[0],'author_malignant')] if ds=='GSE173278' else []):
   x=get(ds,sig,pr,m,v,co);base=get(ds,sig,pr);status='compatible'
   if x.n_eligible_donors<6:status='missing_or_insufficient_donors';reasons.append(ds+':'+m+'/'+v+'/'+co+':insufficient')
   elif np.sign(x.mean_effect)!=np.sign(base.mean_effect):
    status='credible_reverse' if x.CI95_low*x.CI95_high>0 and x.q<=.05 else 'uncertain_reverse';reasons.append(ds+':'+status)
   sensitivity.append({'dataset_id':ds,'method':m,'version':v,'cohort':co,'n':int(x.n_eligible_donors),'mean':float(x.mean_effect) if np.isfinite(x.mean_effect) else None,'q':float(x.q) if np.isfinite(x.q) else None,'status':status})
  pairs=PA[(PA.dataset_id==ds)&(PA.signature_id==sig)&(PA.program==pr)&(PA.B_model=='M2')&PA.comparison.isin(['input_removal','composition'])]
  if (pairs.n_common_donors<6).any():reasons.append(ds+':paired_sensitivity_common_donors_lt6')
 small=[get(ds,sig,pr) for ds in ['GSE141946','GSE202263']];limits=[]
 for x in small:
  if not x.n_eligible_donors:limits.append(x.dataset_id+':HOLD')
  elif np.isfinite(signs[0]) and np.sign(x.mean_effect)!=signs[0]:limits.append(x.dataset_id+':opposed_descriptive_direction')
  else:limits.append(x.dataset_id+':small_n_direction_only')
 quals.append({'signature_id':sig,'drug':SIGS[sig][0],'program':pr,'classification':'eligible_for_independent_exploratory_test' if not reasons else 'HOLD_not_qualified','reasons':';'.join(dict.fromkeys(reasons)),'PDAC_n':int(main[0].n_eligible_donors),'PDAC_mean':main[0].mean_effect,'PDAC_q':main[0].q,'GBM173_n':int(main[1].n_eligible_donors),'GBM173_mean':main[1].mean_effect,'GBM173_q':main[1].q,'sensitivity_details':json.dumps(sensitivity,ensure_ascii=False),'small_study_limits':';'.join(limits),'original_24':'0/24 unchanged'})
pd.DataFrame(quals).to_csv(R/'额外状态候选判定.csv',index=False,encoding='utf-8-sig')
save(R/'checks/summary_receipt.json',{'utc':now(),'unit_rows':len(U),'donor_rows':len(D),'evidence_rows':len(E),'family_counts':E.groupby('family').size().to_dict(),'paired_rows':len(PA),'LOO_rows':len(LO),'candidate_counts':pd.DataFrame(quals).classification.value_counts().to_dict(),'no_cell_p':True,'no_prior_q_changed':True})
log('donor_summaries_complete',n_evidence=len(E),n_pairs=len(PA),n_new_model_refits=0)
print('SUMMARIES_COMPLETE',len(E),'evidence;',len(PA),'pairs;',len(quals),'candidate rows',flush=True)
