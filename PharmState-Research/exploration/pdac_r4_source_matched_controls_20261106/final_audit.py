from common import *
import time
cfg=json.loads((R/'protocol.json').read_text(encoding='utf-8'));deci=json.loads((R/'decision.json').read_text());checks=[]
def check(name,ok,details):checks.append(dict(check=name,passed=bool(ok),details=details))
orig=json.loads((R/'input_manifest.json').read_text(encoding='utf-8'))['files'];changed=[]
for a in orig:
    p=Path(a['path'])
    if not p.exists() or sha(p)!=a['sha256']:changed.append(a['path'])
check('tracked_original_inputs_unchanged',not changed,dict(n_checked=len(orig),changed=changed))
code=json.loads((R/'execution_code_freeze.json').read_text());extension=json.loads((R/'resource_extension.json').read_text(encoding='utf-8')) if (R/'resource_extension.json').exists() else None
mismatch=[a['path'] for a in code['files'] if sha(R/a['path'])!=(extension['extended_pipeline_sha256'] if extension and a['path']=='run_pipeline.R' else a['sha256'])]
check('scientific_code_and_frozen_inputs_unchanged',not mismatch and (not extension or extension['scientific_code_unchanged_verified']),dict(mismatch=mismatch,resource_only_extension=bool(extension)))
check('protocol_freeze_unchanged',sha(R/'protocol.json')==json.loads((R/'protocol_freeze.json').read_text())['sha256'],sha(R/'protocol.json'))
meta=pd.read_csv(R/'assets/PDO_metadata.csv');receipts=[]
for sid in meta.source_id:
    a=json.loads((R/'cache'/(sid+'.ucell_receipt.json')).read_text());b=json.loads((R/'scores'/(sid+'.complete.json')).read_text());receipts.append(a)
    check('scores_'+sid,a['max_official_difference']<1e-12 and a['max_old_real_difference']<1e-12 and all(x['same_missing'] and x['same_labels'] and x['max_difference']<1e-10 for x in b['real_identity_checks']),a)
pd.DataFrame(receipts).to_csv(R/'tables/UCell_official_calibration_receipts.csv',index=False)
cat=pd.read_csv(R/'contrast_catalog.csv');gr=pd.read_csv(R/'tables/group_summary.csv');check('all_group_rows_retained',len(gr)==12*1596 and not gr.duplicated(['contrast_id','pdo_id']).any(),dict(n_rows=len(gr),status_counts=gr.status.value_counts().to_dict()))
expected=set(cat.contrast_id)|{f'{s}__omit_{p}' for s in cat.loc[cat.family.eq('real'),'contrast_id'] for p in meta.pdo_id}
rr=pd.read_csv(R/'tables/run_receipts.csv');check('all_expected_receipts',set(rr.folder)==expected and len(rr)==1644,dict(n_expected=len(expected),n_actual=len(rr),statuses=rr.status.value_counts().to_dict()))
check('all_pipeline_runs_completed',rr.status.eq('COMPLETE_EXPLORATORY').all(),rr.status.value_counts().to_dict())
p=pd.read_csv(R/'tables/all_pathways.csv.gz',keep_default_na=False);cov=pd.read_csv(R/'tables/all_pathway_coverage.csv.gz')
check('all50_pathways_accounted_in_both_backgrounds',len(cov)==164400 and cov.groupby(['analysis_id','mode']).size().eq(50).all() and not cov.duplicated(['analysis_id','mode','pathway']).any(),dict(n_coverage_rows=len(cov),n_tested_rows=len(p),statuses=cov.status.value_counts().to_dict()))
merged_cov=cov.merge(p[['analysis_id','mode','pathway']],on=['analysis_id','mode','pathway'],how='left',indicator=True,validate='one_to_one');check('tested_and_not_tested_coverage_explicit',((merged_cov.status.eq('TESTED'))==(merged_cov['_merge']=='both')).all(),cov.status.value_counts().to_dict())
check('all_NES_and_P_finite',np.isfinite(p[['NES','pval']].to_numpy()).all(),{'minimum_P':float(p.pval.min()),'n_zero_P':int((p.pval==0).sum())})
rem=p[p['mode'].eq('remove_input_union')];check('removed_input_leading_edges_have_no_input_genes',rem.leading_edge_union_input_n.eq(0).all() and rem.leading_edge_own_input_n.eq(0).all(),len(rem))
check('real16_pathway_results_reproduced',deci['max_existing_NES_difference']<1e-10,deci['max_existing_NES_difference'])
check('both199_control_families_complete',all(x['n_complete']==199 and x['n_missing']==0 for x in deci['controls']),deci['controls'])
sizes=sum(f.stat().st_size for f in R.rglob('*') if f.is_file());check('disk_budget',sizes<=20*1024**3,dict(bytes=sizes,GiB=sizes/1024**3))
logs=[json.loads(s) for s in (R/'logs/resources.jsonl').read_text().splitlines()];resource=dict(n_snapshots=len(logs),min_observed_free_GiB=min(x['free_GiB'] for x in logs),max_observed_task_GiB=max(x['task_GiB'] for x in logs),limitation='Periodic host snapshots, not continuous peak-memory measurement')
check('observed_host_memory_above_reserve',resource['min_observed_free_GiB']>=.5,resource)
end=json.loads((R/'full_execution.json').read_text());from datetime import datetime
elapsed=datetime.fromisoformat(end['utc']).timestamp()-json.loads((R/'execution_start.json').read_text())['epoch'];hours=extension['new_wall_clock_hours'] if extension else 4;check('inference_within_authorized_budget',elapsed<=hours*3600,dict(elapsed_seconds=elapsed,budget_seconds=hours*3600))
pd.DataFrame([dict(check=x['check'],passed=x['passed'],details=json.dumps(x['details'],ensure_ascii=False)) for x in checks]).to_csv(R/'tables/final_checks.csv',index=False)
result=dict(utc=now(),numerical_and_delivery_checks='PASS' if all(x['passed'] for x in checks) else 'REVIEW_REQUIRED',scientific_decision=deci['decision'],scientific_scope='Exploratory relative predicted S/R association only; production release and actual response validation remain unchanged',checks=checks)
failed=[a['check'] for a in checks if not a['passed']]
if failed==['observed_host_memory_above_reserve'] and (R/'resource_exception_review.json').exists():
    review=json.loads((R/'resource_exception_review.json').read_text())
    assert review['resource_log_sha256']==sha(R/'logs/resources.jsonl')
    result.update(numerical_and_delivery_checks='COMPLETED_WITH_RESOURCE_EXCEPTION',numerical_validation='PASS',resource_reserve_validation='FAILED_REVIEWED_AND_RETAINED',resource_exception_review='resource_exception_review.json')
jsave(R/'final_checks.json',result)
event('final_audit','completed',['statistical-analysis'],['input_manifest.json','execution_code_freeze.json','runs/','decision.json'],['final_checks.json','tables/final_checks.csv'],f"Numerical/delivery={result['numerical_and_delivery_checks']}; scientific diagnostic decision={deci['decision']}. These are distinct statuses. No production/release writes.")
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False,indent=2),flush=True)
