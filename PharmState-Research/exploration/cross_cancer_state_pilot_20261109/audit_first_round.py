"""Independent audit of delivered values, units, labels, source preservation and gates."""
from run_scores import R,P,B,sha,save,plans,sigs,cfg
import json,datetime,itertools,sys
import pandas as pd,numpy as np,h5py,anndata as ad
from scipy.stats import false_discovery_control
checks=[]
def check(name,ok,detail=''):
 checks.append({'check':name,'pass':bool(ok),'detail':str(detail)})
 if not ok:raise AssertionError(name+': '+str(detail))
E=pd.read_csv(R/'跨研究_药物_状态_证据表.csv');D=pd.read_csv(R/'tables/donor_effects.csv');U=pd.read_csv(R/'tables/unit_effects_all_planned.csv')
check('frozen_protocol_hash',sha(R/'protocol.json')==json.loads((R/'checks/protocol_freeze.json').read_text())['protocol_sha256'])
check('frozen_unit_plan_hash',sha(R/'metadata/unit_plan.csv')==cfg['unit_plan_sha256'])
check('frozen_program_gene_lists',sha(R/'assets/proposed_program_gene_sets.json')==cfg['programs']['fixed_lists_sha256'])
check('coverage_approved_before_association',json.loads((R/'coverage_decision.json').read_text(encoding='utf-8'))['status']=='APPROVED')
check('interpretation_rules_before_results',not json.loads((R/'checks/interpretation_rules_freeze.json').read_text())['new_state_associations_present'])
check('complete_10_strata_matrix',len(E)==1760,len(E));check('complete_91_unit_matrix',len(U)==len(plans)*11*2*4*2,len(U))
key=['dataset_id','stratum','signature_id','method','program','version']
check('unique_comparison_keys',not E.duplicated(key).any());check('unique_donor_keys',not D.duplicated(key+['donor_id']).any());check('unique_unit_keys',not U.duplicated(['unit_id','signature_id','method','program','version']).any())
for fam,n in [('main_ucell_120',120),('main_bcs_120',120),('alternative_200',200),('no_input_440',440)]:
 a=E[E.family==fam];check(fam+'_complete_slots',len(a)==n);p=a.exact_sign_flip_p.to_numpy();q=false_discovery_control(np.nan_to_num(p,nan=1));good=np.isfinite(p);check(fam+'_BH_verified',np.allclose(q[good],a.new_family_BH_q.to_numpy()[good],atol=1e-12,rtol=0));check(fam+'_missing_q_not_zero',a.new_family_BH_q.to_numpy()[~good].size==np.isnan(a.new_family_BH_q.to_numpy()[~good]).sum())
check('small_n_no_inference',E.loc[E.n_eligible_donors<6,['exact_sign_flip_p','CI95_low','CI95_high']].isna().all().all())
check('background_no_inference',E.loc[~E.is_main,['exact_sign_flip_p','CI95_low','CI95_high']].isna().all().all())
check('HOLD_effects_missing',E.loc[E.n_eligible_donors==0,['mean_S_minus_R','exact_sign_flip_p','CI95_low','CI95_high']].isna().all().all())
for vals,a in U.groupby(key+['donor_id'],sort=False):
 hit=D
 for k,v in zip(key+['donor_id'],vals):hit=hit[hit[k]==v]
 v=a.S_minus_R.dropna().to_numpy();expected=v.mean() if len(v) else np.nan
 check('donor_equal_unit_'+str(vals),len(hit)==1 and ((np.isnan(expected) and pd.isna(hit.S_minus_R.iloc[0])) or np.isclose(expected,hit.S_minus_R.iloc[0],atol=1e-12,rtol=0)))
for vals,a in D.groupby(key,sort=False):
 hit=E
 for k,v in zip(key,vals):hit=hit[hit[k]==v]
 v=a.S_minus_R.dropna().to_numpy();z=hit.iloc[0];check('donor_denominator_'+str(vals),len(v)==z.n_eligible_donors and np.sum(v>0)==z.n_positive and np.sum(v<0)==z.n_negative)
 if np.isfinite(z.exact_sign_flip_p):
  signs=np.array(list(itertools.product([-1,1],repeat=len(v))));p=np.mean(np.abs(signs@v/len(v))>=abs(v.mean())-1e-14);check('sign_flip_'+str(vals),abs(p-z.exact_sign_flip_p)<1e-12)
# Full label audit for all new scores, and reference integrity for old PDAC.
for row in plans.to_dict('records'):
 f=R/'units'/row['unit_id']
 if row['attempt_scoring']:
  s=pd.read_csv(f/'scores_labels.csv.gz');c=pd.read_csv(f/'cell_technical.csv.gz');check(row['unit_id']+'_all11_scores',len(s)==row['n_cells']*11 and s.groupby('signature_id').size().eq(row['n_cells']).all())
  check(row['unit_id']+'_official_process_exit',json.loads((f/'process_exit.json').read_text())['returncode']==0)
  for sid,z in s.groupby('signature_id'):
   check(row['unit_id']+sid+'_cell_axis',z.cell_id.tolist()==c.cell_id.tolist());check(row['unit_id']+sid+'_eligibility',np.array_equal(z.eligible,z.detected_up+z.detected_down>=50))
   for m in ['ucell_signed','bcs']:
    val=z[m].to_numpy();lab=z[m+'_label'].to_numpy();good=np.isfinite(val);nS=np.sum(lab=='pred_S');nR=np.sum(lab=='pred_R');check(row['unit_id']+sid+m+'_missing_not_scored',np.all(lab[~good]=='not_scored'))
    if nS or nR:
     lo,hi=np.quantile(val[good],[.25,.75],method='linear');check(row['unit_id']+sid+m+'_strict_gate',good.sum()>=400 and nS>=100 and nR>=100 and np.unique(val[good]).size>=4 and np.array_equal(lab=='pred_S',val>hi) and np.array_equal(lab=='pred_R',val<lo))
 elif row['dataset_id']=='Krieger2021_PDAC':
  rec=json.loads((f/'states_complete.json').read_text(encoding='utf-8'));check(row['unit_id']+'_old_scores_reused',rec['existing_scores_labels_reused']);check(row['unit_id']+'_identical_programs_reused',set(rec['existing_program_columns_reused'])=={'cycle_program__common_raw4','apoptosis_program__common_raw4'})
 elif row['pre_score_hold']:check(row['unit_id']+'_not_scored',not(f/'scored.json').exists())
# Independently recompute native raw-library totals and detected counts from H5 sparse arrays.
axis=json.loads((R/'metadata/axis_preflight.json').read_text(encoding='utf-8'))
for info in axis:
 ds=info['dataset_id']
 if ds not in ['GSE173278','GSE141946','GSE202263']:continue
 check(ds+'_original_matrix_sha_preserved',sha(info['path'])==info['source_sha256'])
 a=ad.read_h5ad(info['path'],backed='r');ob=a.obs.copy();aa=a.file['X'];ptr=aa['indptr'][:];total=np.zeros(a.n_obs);det=np.zeros(a.n_obs,dtype=np.int64);encoding=aa.attrs['encoding-type']
 if encoding=='csc_matrix':
  for j in range(0,a.n_vars,256):
   lo,hi=int(ptr[j]),int(ptr[min(j+256,a.n_vars)]);ix=aa['indices'][lo:hi];v=aa['data'][lo:hi];total+=np.bincount(ix,weights=v,minlength=a.n_obs);det+=np.bincount(ix[v>0],minlength=a.n_obs)
 else:
  for j in range(0,a.n_obs,256):
   end=min(j+256,a.n_obs);lo,hi=int(ptr[j]),int(ptr[end]);v=aa['data'][lo:hi];rows=np.repeat(np.arange(j,end),np.diff(ptr[j:end+1]));total+=np.bincount(rows,weights=v,minlength=a.n_obs);det+=np.bincount(rows[v>0],minlength=a.n_obs)
 a.file.close();native=pd.DataFrame({'cell_id':ob.cell_id.astype(str),'raw_total':total,'raw_detected':det}).set_index('cell_id')
 for row in plans[(plans.dataset_id==ds)&plans.attempt_scoring].to_dict('records'):
  t=pd.read_csv(R/'units'/row['unit_id']/'cell_technical.csv.gz');source=native.loc[t.cell_id];check(row['unit_id']+'_native_library_exact',np.array_equal(t.n_counts.to_numpy(),source.raw_total.to_numpy()) and np.array_equal(t.n_genes.to_numpy(),source.raw_detected.to_numpy()))
  oo=ob[ob.group_id==row['group_id']];check(row['unit_id']+'_native_donor_axis',oo.donor_id.astype(str).str.replace(ds+'::','',regex=False).eq(row['donor_id'].replace(ds+'::','')).all())
# Old report source hashes provide an independent pre-task preservation baseline.
old=B/'manuscript/r1_r4_results_integration_20261109';src=pd.read_csv(old/'来源清单.csv');pres=[]
for z in src.to_dict('records'):
 p=P/str(z['实际文件']) if not __import__('pathlib').Path(str(z['实际文件'])).is_absolute() else __import__('pathlib').Path(z['实际文件'])
 if p.exists():
  same=sha(p)==z['SHA256'];pres.append({'path':str(p),'same_as_previous_manuscript_source_record':same});check('prior_source_unchanged_'+str(p),same)
save(R/'checks/preserved_prior_sources.json',pres)
save(R/'checks.json',{'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'PASS_NUMERICAL_AND_SCOPE_AUDIT_NOT_EFFICACY_VALIDATION','n_checks':len(checks),'n_pass':sum(c['pass'] for c in checks),'n_fail':sum(not c['pass'] for c in checks),'checks':checks,'limits':['author Seurat-only shutdown fault retained in adaptation report','no independent clinical drug validation','no causal cancer comparison']})
print('AUDIT_PASS',len(checks),flush=True)
