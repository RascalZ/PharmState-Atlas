"""Frozen four-program associations only. No DE, enrichment, fitting or score recomputation."""
from run_scores import R,P,B,cfg,sigs,plans,sha,save,read_bin,check_budget
import sys,json,gc,datetime,itertools,hashlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr,false_discovery_control
XOLD=B/'exploration/pdac_predicted_sr_20261105';V=B/'scoring/signature_validation_20261105'
OLD_SCORE_HASH={x['path'].replace('\\','/'):x['sha256'] for x in json.loads((V/'delivery_manifest.json').read_text(encoding='utf-8'))['files']}
OLD_GROUP_HASH={x['path'].replace('\\','/'):x['sha256'] for x in json.loads((XOLD/'delivery_manifest.json').read_text(encoding='utf-8'))['files']}
defs=json.loads((R/'assets/proposed_program_gene_sets.json').read_text(encoding='utf-8'));methods=['ucell_signed','bcs'];versions=['common_raw4','common_raw4_remove_all11']
decision=json.loads((R/'coverage_decision.json').read_text(encoding='utf-8'));assert decision['status']=='APPROVED' and decision['gene_list_sha256']==sha(R/'assets/proposed_program_gene_sets.json')
assert all(decision[x] for x in versions)
def program_scores(X,genes,reuse_values=None):
 gi={g:i for i,g in enumerate(genes)};tot=np.asarray(X.sum(axis=0)).ravel();out={} if reuse_values is None else dict(reuse_values)
 for name,d in defs.items():
  for v in versions:
   if name+'__'+v in out:continue
   ix=[gi[g] for g in d[v]];assert len(ix)==len(d[v]);a=X[ix,:].toarray();out[name+'__'+v]=np.log1p(a*(10000/tot)[None,:]).mean(axis=0)
 return out
def program_adapter_check():
 if (R/'checks/program_adapter_check.json').exists():
  previous=json.loads((R/'checks/program_adapter_check.json').read_text(encoding='utf-8'));assert previous['approval_sha256']==sha(R/'coverage_decision.json');assert all(z['status']=='PASS_NUMERICAL_ONLY' for z in previous['checks']);return
 checks=[]
 for ds in ['GSE173278','GSE141946','GSE202263']:
  f=R/'adaptation'/ds;assert (f/'checks.json').exists();X,genes,cells=read_bin(f);p=program_scores(X,genes);dense=X.toarray();gi={g:i for i,g in enumerate(genes)};err=0
  for name,d in defs.items():
   for ver in versions:
    z=[]
    for j in range(len(cells)):
     z.append(sum(float(np.log1p(dense[gi[g],j]*10000/dense[:,j].sum())) for g in d[ver])/len(d[ver]))
    err=max(err,float(np.max(np.abs(p[name+'__'+ver]-z))))
  assert err<1e-12;checks.append({'dataset_id':ds,'status':'PASS_NUMERICAL_ONLY','n_program_versions':8,'max_abs_error':err,'n_cells':len(cells)})
 save(R/'checks/program_adapter_check.json',{'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'approval_sha256':sha(R/'coverage_decision.json'),'checks':checks,'no_associations_before_this_check':True})
def pdac_input(row):
 sid=row['source_specimen'];f=V/'inputs'/sid
 for name in ['x.bin','i.bin','p.bin','genes.txt','cells.txt','cell_scores.csv.gz']:assert sha(f/name)==OLD_SCORE_HASH['inputs/'+sid+'/'+name],('changed old input',sid,name)
 for name in ['cell_annotations.csv.gz','cell_prediction_labels.csv.gz']:assert sha(XOLD/'by_PDO'/sid/name)==OLD_GROUP_HASH['by_PDO/'+sid+'/'+name],('changed old labels',sid,name)
 ann=pd.read_csv(XOLD/'by_PDO'/sid/'cell_annotations.csv.gz');cells=ann.cell_id.astype(str).tolist();rawcells=(f/'cells.txt').read_text(encoding='utf-8').splitlines();assert ann.cell.astype(str).tolist()==rawcells
 lab=pd.read_csv(XOLD/'by_PDO'/sid/'cell_prediction_labels.csv.gz');lab=lab[lab.tail_fraction==.25];frames=[]
 for s in sigs:
  rec=pd.DataFrame({'cell_id':cells,'signature_id':s['signature_id'],'drug':s['measured_drug'],'source':s['study'],'primary_signature':s['primary_for_drug']})
  for m in methods:
   z=lab[(lab.signature_id==s['signature_id'])&(lab.method==m)].set_index('cell_id').loc[cells];rec[m]=z.continuous_score.to_numpy();rec[m+'_label']=z.predicted_label.to_numpy()
  frames.append(rec)
 ann['author_cell_type']='marker_only:'+ann.lineage_evidence.astype(str);ann['unit_id']=row['unit_id'];ann['donor_id']=row['donor_id']
 return f,ann,pd.concat(frames),[XOLD/'by_PDO'/sid/'cell_annotations.csv.gz',XOLD/'by_PDO'/sid/'cell_prediction_labels.csv.gz',f/'cell_scores.csv.gz']
def rho(a,b):
 ok=np.isfinite(a)&np.isfinite(b)
 return float(spearmanr(a[ok],b[ok]).statistic) if ok.sum()>2 and np.ptp(a[ok])>0 and np.ptp(b[ok])>0 else np.nan
def jacc(a,b):
 den=np.sum(a|b);return float(np.sum(a&b)/den) if den else np.nan
def calculate_unit(row):
 check_budget();out=R/'units'/row['unit_id'];out.mkdir(exist_ok=True)
 if (out/'states_complete.json').exists():print('REUSE_STATES',row['unit_id'],flush=True);return
 reuse=row['dataset_id']=='Krieger2021_PDAC';paths=[]
 if row['pre_score_hold']:return
 if reuse:f,ann,scores,paths=pdac_input(row)
 else:
  f=out;assert (f/'scored.json').exists();sr=json.loads((f/'scored.json').read_text(encoding='utf-8'));assert sr['score_sha256']==sha(f/'scores_labels.csv.gz') and sr['protocol_sha256']==sha(R/'protocol.json');ann=pd.read_csv(f/'cell_technical.csv.gz');scores=pd.read_csv(f/'scores_labels.csv.gz');paths=[f/'scores_labels.csv.gz',f/'cell_technical.csv.gz']
 X,genes,rawcells=read_bin(f);cells=ann.cell_id.tolist();assert X.shape[1]==len(ann)
 # Reuse exactly identical PDAC cycle/apoptosis program values; derive only changed lists.
 reusevals={};reusecols=[]
 if reuse:
  gi=set(genes)
  for name,d in defs.items():
   if set(d['original'])&gi==set(d['common_raw4']):
    reusevals[name+'__common_raw4']=ann[name].to_numpy();reusecols.append(name+'__common_raw4')
 vals=program_scores(X,genes,reusevals)
 prog=pd.DataFrame({'cell_id':cells,**vals});prog.to_csv(out/'program_scores.csv.gz',index=False,compression='gzip');del X;gc.collect()
 summaries=[];tech=[];composition=[];agreement=[];coverage=[];by={s:df.set_index('cell_id').loc[cells] for s,df in scores.groupby('signature_id')}
 group_reasons={} if reuse else {(z.signature_id,z.method):z.status for z in pd.read_csv(f/'group_summary.csv').itertuples()}
 for s in sigs:
  sf=by[s['signature_id']]
  for m in methods:
   labels=sf[m+'_label'].to_numpy();score=sf[m].to_numpy();isS=labels=='pred_S';isR=labels=='pred_R';nS=int(isS.sum());nR=int(isR.sum());groupable=nS>=100 and nR>=100
   for feature,arr in [('log1p_UMI',np.log1p(ann.n_counts.to_numpy())),('n_genes',ann.n_genes.to_numpy())]:
    tech.append({'unit_id':row['unit_id'],'signature_id':s['signature_id'],'method':m,'feature':feature,'rho':rho(score,arr),'S_minus_R':float(arr[isS].mean()-arr[isR].mean()) if groupable else np.nan,'n_finite':int(np.isfinite(score).sum()),'n_S':nS,'n_R':nR})
   for label,mask in [('all',np.ones(len(cells),bool)),('pred_S',isS),('pred_R',isR)]:
    for cat in sorted(ann.author_cell_type.unique()):
     n=int(np.sum(mask));k=int(np.sum(mask&(ann.author_cell_type.to_numpy()==cat)));composition.append({'unit_id':row['unit_id'],'signature_id':s['signature_id'],'method':m,'label':label,'author_cell_type':cat,'n_cells':n,'n_type':k,'fraction':k/n if n else np.nan})
   for name in defs:
    for ver in versions:
     arr=vals[name+'__'+ver];reason='' if groupable else 'grouping_HOLD:'+group_reasons.get((s['signature_id'],m),'strict_tail_grouping');sdS=float(np.std(arr[isS],ddof=1)) if nS>1 else np.nan;sdR=float(np.std(arr[isR],ddof=1)) if nR>1 else np.nan
     if groupable and (sdS**2<=1e-12 or sdR**2<=1e-12 or not np.isfinite(arr).all()):reason='program_degenerate_or_nonfinite_HOLD'
     summaries.append({'unit_id':row['unit_id'],'signature_id':s['signature_id'],'method':m,'program':name,'version':ver,'n_finite':int(np.isfinite(score).sum()),'n_S':nS,'n_R':nR,'mean_S':float(arr[isS].mean()) if nS else np.nan,'mean_R':float(arr[isR].mean()) if nR else np.nan,'S_minus_R':float(arr[isS].mean()-arr[isR].mean()) if not reason else np.nan,'sd_S':sdS,'sd_R':sdR,'continuous_rho':rho(score,arr),'nonzero_fraction':float(np.mean(arr!=0)),'status':reason or 'eligible','reused_program_values':name+'__'+ver in reusecols})
  a=sf.ucell_signed.to_numpy();b=sf.bcs.to_numpy();ok=np.isfinite(a)&np.isfinite(b);la=sf.ucell_signed_label.to_numpy();lb=sf.bcs_label.to_numpy();valid=all(np.sum(lab==g)>=100 for lab in [la,lb] for g in ['pred_S','pred_R'])
  agreement.append({'unit_id':row['unit_id'],'kind':'method','signature_id':s['signature_id'],'reference_signature_id':s['signature_id'],'method':'ucell_vs_bcs','score_rho':rho(a,b),'S_jaccard':jacc((la=='pred_S')&ok,(lb=='pred_S')&ok) if valid else np.nan,'R_jaccard':jacc((la=='pred_R')&ok,(lb=='pred_R')&ok) if valid else np.nan,'n_common':int(ok.sum()),'status':'eligible' if valid else 'grouping_HOLD'})
  if not s['primary_for_drug']:
   base=next(x for x in sigs if x['primary_for_drug'] and x['measured_drug']==s['measured_drug']);ref=by[base['signature_id']]
   for m in methods:
    a=ref[m].to_numpy();b=sf[m].to_numpy();ok=np.isfinite(a)&np.isfinite(b);la=ref[m+'_label'].to_numpy();lb=sf[m+'_label'].to_numpy();valid=all(np.sum(lab==g)>=100 for lab in [la,lb] for g in ['pred_S','pred_R'])
    agreement.append({'unit_id':row['unit_id'],'kind':'source','signature_id':s['signature_id'],'reference_signature_id':base['signature_id'],'method':m,'score_rho':rho(a,b),'S_jaccard':jacc((la=='pred_S')&ok,(lb=='pred_S')&ok) if valid else np.nan,'R_jaccard':jacc((la=='pred_R')&ok,(lb=='pred_R')&ok) if valid else np.nan,'n_common':int(ok.sum()),'status':'eligible' if valid else 'grouping_HOLD'})
 pd.DataFrame(summaries).to_csv(out/'unit_effects.csv',index=False);pd.DataFrame(tech).to_csv(out/'technical_associations.csv',index=False);pd.DataFrame(composition).to_csv(out/'composition.csv',index=False);pd.DataFrame(agreement).to_csv(out/'label_agreement.csv',index=False)
 save(out/'states_complete.json',{'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'n_cells':len(cells),'n_effect_rows':len(summaries),'protocol_sha256':sha(R/'protocol.json'),'coverage_decision_sha256':sha(R/'coverage_decision.json'),'existing_scores_labels_reused':reuse,'existing_program_columns_reused':reusecols,'sources':[{'path':str(p),'sha256':sha(p)} for p in paths],'no_new_scores_for_PDAD':True})
 print('STATES_COMPLETE',row['unit_id'],len(cells),flush=True)
def summarize():
 keys=['dataset_id','stratum','is_main','signature_id','method','program','version'];allrows=[];tables={k:[] for k in ['technical_associations','composition','label_agreement']}
 for row in plans.to_dict('records'):
  f=R/'units'/row['unit_id'];meta={k:row[k] for k in ['dataset_id','stratum','is_main','donor_id','group_id','unit_id']}
  if (f/'unit_effects.csv').exists():
   a=pd.read_csv(f/'unit_effects.csv');a=a.assign(**{k:v for k,v in meta.items() if k!='unit_id'});allrows.append(a)
   for key in tables:
    t=pd.read_csv(f/(key+'.csv'));tables[key].append(t.assign(**{k:v for k,v in meta.items() if k!='unit_id'}))
  else:
   for s,m,pr,v in itertools.product(sigs,methods,defs,versions):allrows.append(pd.DataFrame([{**meta,'signature_id':s['signature_id'],'method':m,'program':pr,'version':v,'n_finite':np.nan,'n_S':np.nan,'n_R':np.nan,'S_minus_R':np.nan,'continuous_rho':np.nan,'status':row['pre_score_hold'] or 'technical_not_completed_HOLD'}]))
 units=pd.concat(allrows,ignore_index=True);units.to_csv(R/'tables/unit_effects_all_planned.csv',index=False)
 for key,ts in tables.items():pd.concat(ts,ignore_index=True).to_csv(R/'tables'/(key+'.csv.gz'),index=False,compression='gzip')
 donors=[]
 for vals,a in units.groupby(keys+['donor_id'],dropna=False,sort=True):
  good=a[np.isfinite(a.S_minus_R)];v=good.S_minus_R.to_numpy();donors.append(dict(zip(keys+['donor_id'],vals))|{'S_minus_R':float(v.mean()) if len(v) else np.nan,'n_eligible_units':len(v),'n_planned_units':len(a),'n_S':int(good.n_S.sum()),'n_R':int(good.n_R.sum()),'unit_min':float(v.min()) if len(v) else np.nan,'unit_max':float(v.max()) if len(v) else np.nan,'n_units_positive':int(np.sum(v>0)),'n_units_negative':int(np.sum(v<0)),'unit_ids':';'.join(good.unit_id),'excluded_units_reasons':';'.join(x.unit_id+':'+x.status for x in a[~np.isfinite(a.S_minus_R)].itertuples()),'mean_unit_continuous_rho':float(a.continuous_rho.mean()) if a.continuous_rho.notna().any() else np.nan})
 donor=pd.DataFrame(donors);donor.to_csv(R/'tables/donor_effects.csv',index=False)
 old=pd.read_csv(XOLD/'summaries/patient_effect_statistics.csv');old_eff=pd.read_csv(XOLD/'summaries/patient_paired_effects.csv');evidence=[];reused=[]
 for vals,a in donor.groupby(keys,dropna=False,sort=True):
  k=dict(zip(keys,vals));sig=next(s for s in sigs if s['signature_id']==k['signature_id']);v=a.S_minus_R.dropna().to_numpy();n=len(v);mu=float(v.mean()) if n else np.nan;p=lo=hi=np.nan;usedold=False
  if n>=6 and k['is_main']:
   if k['dataset_id']=='Krieger2021_PDAC' and k['version']=='common_raw4' and k['program'] in ['cycle_program','apoptosis_program'] and sig['primary_for_drug']:
    oe=old_eff[(old_eff.kind=='program')&(old_eff.feature==k['program'])&(old_eff.drug==sig['measured_drug'])&(old_eff.method==k['method'])].sort_values('pdo_id');assert np.allclose(v,oe.S_minus_R.to_numpy(),atol=1e-12,rtol=0)
    st=old[(old.kind=='program')&(old.feature==k['program'])&(old.drug==sig['measured_drug'])&(old.method==k['method'])].iloc[0];mu=float(st.mean_S_minus_R);lo=float(st.bootstrap_CI95_low);hi=float(st.bootstrap_CI95_high);p=float(st.exact_two_sided_sign_flip_P);usedold=True;reused.append(k)
   else:
    seed=20261109+int(hashlib.sha256('|'.join(str(x) for x in vals).encode()).hexdigest()[:8],16);rng=np.random.default_rng(seed);boot=v[rng.integers(0,n,size=(20000,n))].mean(axis=1);lo,hi=np.quantile(boot,[.025,.975]);signs=np.array(list(itertools.product([-1,1],repeat=n)),dtype=np.int8);p=float((np.abs(signs@v/n)>=abs(mu)-1e-14).mean())
  fam='background_descriptive_only'
  if k['is_main']:
   if k['version']=='common_raw4_remove_all11':fam='no_input_440'
   elif not sig['primary_for_drug']:fam='alternative_200'
   else:fam='main_ucell_120' if k['method']=='ucell_signed' else 'main_bcs_120'
  reason=';'.join(sorted(set(z for z in a.excluded_units_reasons if z)))
  limits={'Krieger2021_PDAC':'already-viewed pilot; malignancy not approved; passage unavailable','GSE173278':'PDE mixed composition; 17–55 day first generation; no exact unit age','GSE141946':'n<=3 donors; accepted map lacks cell type; clinical pretreatment unresolved','GSE202263':'n<=3 primary donors; author cancer subset; distinct tissue and passages','GSE120065':'TPM; 88 cells per unit; no UMI adapter'}[k['dataset_id']]
  evidence.append(k|{'drug':sig['measured_drug'],'signature_source':sig['study'],'primary_signature':sig['primary_for_drug'],'n_planned_donors':len(a),'n_eligible_donors':n,'n_eligible_units':int(a.n_eligible_units.sum()),'n_S_cells':int(a.n_S.sum()),'n_R_cells':int(a.n_R.sum()),'mean_S_minus_R':mu,'donor_min':float(v.min()) if n else np.nan,'donor_max':float(v.max()) if n else np.nan,'n_positive':int((v>0).sum()),'n_negative':int((v<0).sum()),'same_as_mean_direction':int(np.sum(v*np.sign(mu)>0)) if n else 0,'CI95_low':lo,'CI95_high':hi,'exact_sign_flip_p':p,'inference_status':'donor_inference' if np.isfinite(p) else ('descriptive_only_small_n_or_background' if n else 'HOLD'),'CI_unit':'independent donor bootstrap' if np.isfinite(lo) else 'not computed','family':fam,'reused_old_statistics':usedold,'missing_or_excluded_reasons':reason,'composition_technical_limits':limits,'source_sensitivity':'available' if sum(s['measured_drug']==sig['measured_drug'] for s in sigs)>1 else 'not_tested_no_alternative','program_gene_n':len(defs[k['program']][k['version']]),'interpretation':'relative predicted groups, expression association only; no drug efficacy/cancer causal claim'})
 e=pd.DataFrame(evidence);e['new_family_BH_q']=np.nan;e['family_planned_slots']=np.nan
 for fam,expected in [('main_ucell_120',120),('main_bcs_120',120),('alternative_200',200),('no_input_440',440)]:
  ix=e.index[e.family==fam];assert len(ix)==expected,(fam,len(ix));pv=e.loc[ix,'exact_sign_flip_p'].to_numpy();q=false_discovery_control(np.where(np.isfinite(pv),pv,1.));e.loc[ix,'family_planned_slots']=expected;e.loc[ix,'new_family_BH_q']=np.where(np.isfinite(pv),q,np.nan)
 e.to_csv(R/'跨研究_药物_状态_证据表.csv',index=False,encoding='utf-8-sig');e.to_csv(R/'tables/evidence_all.csv',index=False);save(R/'checks/state_summary_receipt.json',{'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'n_evidence_rows':len(e),'n_unit_rows':len(units),'n_donor_rows':len(donor),'old_statistics_reused':reused,'no_cell_p_values':True,'no_pooled_cancer_test':True})
 print('COMPLETE_EVIDENCE_MATRIX',len(e),'comparisons',flush=True)
if __name__=='__main__':
 program_adapter_check()
 # Predetermined order; prior PDAC is reused as reference, no new drug scoring.
 for ds in ['GSE173278','GSE141946','GSE202263','Krieger2021_PDAC']:
  for row in plans[(plans.dataset_id==ds)&(plans.pre_score_hold=='')].to_dict('records'):calculate_unit(row)
 summarize()
