from common import *
import re
d=json.loads((R/'decision.json').read_text());a=json.loads((R/'final_checks.json').read_text());q=json.loads((R/'figures/visual_QA.json').read_text())
assert d['decision']=='NO_GO' and d['n_complete_runs']==1644
assert a['numerical_and_delivery_checks']=='COMPLETED_WITH_RESOURCE_EXCEPTION'
c=pd.read_csv(R/'tables/all_source_gene_effect_correlations.csv')
assert len(c)==1596 and not c.duplicated(['pair_id','method','mode']).any() and c.rho_logFC.notna().all()
s=pd.read_csv(R/'tables/real_leading_edge_support_summary.csv')
assert len(s)==16 and s.minimum_n_PDO_both_detected.eq(12).all()
assert len(list((R/'runs').glob('*/gene_results.csv.gz')))==1644
assert len(list((R/'runs').glob('real__*/gene_PDO_differences.csv.gz')))==52
assert all(sha(R/'figures'/f"{x['name']}.png")==x['png_sha256'] for x in q['figures'])
missing=[]
for f in ['报告.md','README.md','检查记录.md']:
    for path in re.findall(r'\]\(([^)]+)\)',(R/f).read_text(encoding='utf-8')):
        if not path.startswith(('https://','http://')) and not (R/path.split('#')[0]).exists():missing.append([f,path])
assert not missing,missing
checks=dict(utc=now(),status='PASS',all_source_gene_correlation_rows=len(c),real_leading_edge_summary_rows=len(s),gene_result_files=1644,real_per_PDO_gene_difference_files=52,per_PDO_gene_difference_scope='Frozen pipeline saves per-gene individual-PDO differences for real4 full views and48 real LOO fits. All1644 runs retain all gene effects and fixed target PDO effects.',final_png_hashes_match_visual_review=True,report_navigation_missing_links=missing,gene_reference_definitions=json.loads((R/'gene_reference_reconciliation.json').read_text(encoding='utf-8'))['status'],scientific_decision=d['decision'],resource_exception='Retained in final_checks.json and resource_exception_review.json')
jsave(R/'delivery_checks.json',checks)
jsave(R/'current_execution_status.json',dict(utc=now(),status='COMPLETED_WITH_RESOURCE_EXCEPTION',running_processes_from_this_task=0,scientific_decision='NO_GO',random_control_pairs_completed=398,total_pipeline_comparisons_completed=1644,actual_LOO_fits_completed=48,numerical_validation='PASS',resource_reserve_validation='FAILED_REVIEWED_AND_RETAINED',independent_PDAC_started=False,GBM_started=False,release_modified=False,entry='报告.md',next='Bounded analysis complete. Incorporate state association/method boundary into R4 or supplement; do not start independent PDAC replication or gene-story search on these results.'))
event('bounded_R4_followup','completed',['statistical-analysis','pathway-enrichment','scientific-visualization'],['decision.json','final_checks.json','delivery_checks.json','报告.md'],['current_execution_status.json','README.md','报告.md','检查记录.md'],'All398 matched pairs and48 actual LOO fits complete,1644/1644 pipeline outputs. Frozen NO_GO triggered by cycle-matched reference78/199 with MC lower>.05; real PDO gate also fails. Independent replication not started. Numerical checks pass; three host-memory-reserve snapshots retained as reviewed resource deviation. Complete files will be hashed by delivery_manifest.py.')
print(json.dumps(checks,ensure_ascii=False,indent=2),flush=True)
