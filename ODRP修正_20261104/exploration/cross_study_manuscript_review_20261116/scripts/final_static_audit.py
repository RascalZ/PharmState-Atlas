"""File, provenance and already-recorded-value checks; no scientific analyses."""
from pathlib import Path
from urllib.parse import unquote
import csv
import datetime
import hashlib
import json
import re
import pandas as pd

task = Path(__file__).resolve().parents[1]
root = task.parent.parent
previous = task.parent / 'cross_study_results_synthesis_20261116'
checks = []

def check(name, passed, detail):
    checks.append({'check':name, 'pass':bool(passed), 'detail':detail})

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

required = ['结论审查与修改表.csv','Results_审查修订稿.md','Methods_初稿.md',
            'Discussion_初稿.md','图表安排与图注.md','缺口与待确认清单.md',
            '审稿结论_大白话.md','核对记录及来源清单.md','activity_log.jsonl',
            'sources/previous_evidence_164.csv','sources/旧证据164项来源定位.csv',
            'sources/实际来源文件哈希与读取.csv','sources/公开文献与数据核对.md']
missing = [x for x in required if not (task/x).is_file() or not (task/x).stat().st_size]
check('required_deliverables_present', not missing, missing)

review = pd.read_csv(task/'结论审查与修改表.csv').fillna('')
expected = {'可保留':40,'需收窄':11,'证据不足应删除':1,'来源冲突待核实':1}
check('claim_categories_and_identifiers',len(review)==53 and review['结论编号'].is_unique and
      review['审查判断'].value_counts().to_dict()==expected,review['审查判断'].value_counts().to_dict())
receipt = json.loads((task/'checks/claim_review_receipt.json').read_text(encoding='utf-8'))
check('review_receipt_matches',sha(task/'结论审查与修改表.csv')==receipt['review_sha256'] and
      receipt['status']=='CLAIM_REVIEW_COMPLETE_BEFORE_NEW_DRAFTING',receipt['utc'])
ev = pd.read_csv(task/'sources/previous_evidence_164.csv').fillna('')
loc = pd.read_csv(task/'sources/旧证据164项来源定位.csv').fillna('')
ids = [f'E{i:03}' for i in range(1,165)]
check('all_164_evidence_rows_traced',ev['证据ID'].tolist()==ids and loc['证据ID'].tolist()==ids and
      all(Path(p).is_file() for p in ev['实际来源文件']), '164 source links; does not assert every row individually checked')
check('scope_of_claim_versus_trace_disclosed',int(loc['本轮关联主结论'].ne('').sum())==105 and
      int(loc['本轮关联主结论'].eq('').sum())==59, '105 directly linked to claims, 59 traced only')
sources = pd.read_csv(task/'sources/实际来源文件哈希与读取.csv').fillna('')
changed = [str(r['source_path']) for _,r in sources.iterrows()
           if not Path(r['source_path']).is_file() or sha(Path(r['source_path']))!=r['sha256']]
check('opened_source_hashes_unchanged',len(sources)==25 and not changed,changed)
source_audit = json.loads((task/'checks/source_values_audit.json').read_text(encoding='utf-8'))
check('previous_static_source_value_checks',source_audit['n_checks']==58 and
      all(c['pass'] for c in source_audit['checks']), '58 recorded source values, row counts and scope checks')

reference_hash = json.loads((previous/'checks/source_integrity_final.json').read_text(encoding='utf-8'))['release_sha256']
release = root/'current_repair_release.json'
check('scientific_release_unchanged_from_prior_audit',sha(release)==reference_hash,sha(release))

figure_files = ['Fig_R3_cycle_donors.pdf','Fig_R3_cycle_donors.png','Fig_R4A_observed_donors.pdf',
                'Fig_R4A_observed_donors.png','Fig_R4B_model_comparison.pdf','Fig_R4B_model_comparison.png']
changed_figures = [f for f in figure_files if sha(task/'figures'/f)!=sha(previous/'figures'/f)]
check('figures_are_exact_copies',not changed_figures,changed_figures)
copied_tables = ['共现二元模型_64项逐供者结果及诊断.csv','共现二元模型_同供者汇总.csv',
                 '共现二元模型_同供者逐项对照.csv','两程序版本_相同供者二元模型汇总.csv',
                 '两程序版本_相同供者二元模型逐项.csv','plot_R3_denominators.csv',
                 'plot_R3_donor_points.csv','plot_R4_full_donors.csv',
                 'R3_首轮六药周期完整表.csv','R3_逐供者周期源数据.csv']
changed_tables = [f for f in copied_tables if sha(task/'tables'/f)!=sha(previous/'tables'/f)]
check('copied_result_tables_are_exact_copies',not changed_tables,changed_tables)

outcomes = pd.read_csv(task/'tables/共现二元模型_64项逐供者结果及诊断.csv')
status_counts = outcomes['fit_status'].value_counts().to_dict()
check('model_locations_not_people',len(outcomes)==64 and status_counts=={'ESTIMABLE':54,
      'HOLD_PRIOR_ZERO_EVENT':8,'HOLD_PRIOR_SUPPORT':2},status_counts)
table1 = pd.read_csv(task/'tables/Table1_数据资格与研究分母.csv')
table2 = pd.read_csv(task/'tables/Table2_先导评分一致性.csv')
check('manuscript_table_shapes',len(table1)==7 and len(table2)==6 and
      table2['n_PDO'].eq(12).all(),{'eligibility_rows':len(table1),'six_drugs':len(table2)})
old_table1 = pd.read_csv(previous/'tables/R1_数据资格与分母.csv')
count_fields = ['登记培养或来源单位','研究内登记供者','登记细胞或核','主要条件单位','主要条件供者','主要条件细胞或核']
check('table1_preserves_registered_counts',table1[['研究']+count_fields].equals(old_table1[['研究']+count_fields]),
      'only narrative fields were revised')
old_stability = pd.read_csv(task.parent/'pdac_predicted_sr_20261105/summaries/stability_summary.csv')
selected = old_stability[(old_stability['kind']=='method') & old_stability['primary_signature']].reset_index(drop=True)
try:
    pd.testing.assert_frame_equal(table2,selected,check_exact=False,rtol=1e-12,atol=1e-12)
    same_stability = True
except AssertionError:
    same_stability = False
check('table2_only_selects_existing_rows',same_stability,'six fixed main signatures, method comparison; no new effect')

method_sources = [
 'exploration/cross_cancer_state_pilot_20261109/方案.md',
 'exploration/cross_cancer_state_pilot_20261109/protocol.json',
 'exploration/cross_cancer_state_pilot_20261109/数据字典与固定面板.md',
 'exploration/cross_cancer_state_pilot_20261109/coverage_decision.json',
 'exploration/cross_cancer_state_pilot_20261109/run_scores.py',
 'exploration/cross_cancer_state_pilot_20261109/score_adapter.R',
 'exploration/cross_cancer_state_refinement_20261110/方案.md',
 'exploration/cross_cancer_state_refinement_20261110/protocol.json',
 'exploration/cross_cancer_state_refinement_20261110/support_lib.R',
 'exploration/cross_cancer_state_refinement_20261110/fit_models.R',
 'exploration/cross_cancer_independent_validation_20261110/protocol.json',
 'exploration/cross_cancer_independent_validation_20261110/metadata/units.csv',
 'exploration/cross_cancer_independent_validation_20261110/results_20261113/核对记录与来源清单.md',
 'exploration/cross_cancer_state_pilot_20261109/tables/all24_observation_qualification.csv',
 'exploration/cross_cancer_state_refinement_20261110/额外状态候选判定.csv',
 'scoring/signature_validation_20261105/algorithm_crosscheck.json',
 'exploration/cross_cancer_state_pilot_20261109/评分适配核对.json',
 'exploration/pdac_predicted_sr_20261105/protocol.json',
 'exploration/pdac_predicted_sr_20261105/prepare_groups.py',
 'scoring/signature_validation_20261105/protocol.json',
 'scoring/signature_validation_20261105/global_validation.csv',
 'scoring/signature_validation_20261105/验证报告.md',
 'exploration/pdac_r4_source_matched_controls_20261106/方案.md',
 'exploration/pdac_r4_source_matched_controls_20261106/decision.json',
 'exploration/pdac_r4_source_matched_controls_20261106/tables/primary_empirical_comparisons.csv',
 'exploration/pdac_oxaliplatin_cooccurrence_20261113/方案.md',
 'exploration/pdac_oxaliplatin_cooccurrence_20261113/protocol.json',
 'exploration/pdac_oxaliplatin_cooccurrence_20261113/checks/final_acceptance.json',
 'exploration/pdac_oxaliplatin_cooccurrence_20261113/results/per_unit_validated',
 'exploration/cross_study_results_synthesis_20261116/共现二元模型_冻结方案.md',
 'exploration/cross_study_results_synthesis_20261116/protocol.json',
 'exploration/cross_study_results_synthesis_20261116/scripts/reconstruct_events.R',
 'exploration/cross_study_results_synthesis_20261116/scripts/detect_separation.py',
 'exploration/cross_study_results_synthesis_20261116/scripts/fit_binary_models.R',
 'exploration/cross_cancer_independent_validation_20261110/repair_20261113/diagnostics',
 'exploration/cross_cancer_independent_validation_20261110/repair_20261113/repaired_scripts/repair_manifest.json',
 'exploration/cross_cancer_independent_validation_20261110/repair_20261113/checks/delivery_audit.json',
 'exploration/cross_cancer_state_pilot_20261109/assets/proposed_program_gene_sets.json',
 'exploration/cross_cancer_independent_validation_20261110/metadata/GSE185214_records.json',
 'exploration/cross_cancer_independent_validation_20261110/downloads/GSE185214/GSE185214_metadata.txt.gz']
missing_method_sources = [p for p in method_sources if not (root/p).exists()]
check('method_and_metadata_paths_exist',not missing_method_sources,
      {'checked':len(method_sources),'missing':missing_method_sources})

mds = list(task.glob('*.md'))+[task/'sources/公开文献与数据核对.md']
broken = []
for f in mds:
    for target in re.findall(r'(?<!!)\[[^\]]+\]\(([^)]+)\)',f.read_text(encoding='utf-8')):
        if target.startswith(('http://','https://','#','mailto:')):continue
        p=unquote(target.split('#')[0])
        if p and not (f.parent/p).exists():broken.append(f'{f.name}: {target}')
check('local_markdown_links_resolve',not broken,broken)

results = (task/'Results_审查修订稿.md').read_text(encoding='utf-8')
discussion = (task/'Discussion_初稿.md').read_text(encoding='utf-8')
methods = (task/'Methods_初稿.md').read_text(encoding='utf-8')
captions = (task/'图表安排与图注.md').read_text(encoding='utf-8')
critical = ['0/24','0/9','54','64','8 项','2 项','p100','HOLD','−0.458','78 对','4 对',
            '0/4','0110','0073','−0.00337','−0.54','+3.82']
check('critical_result_boundaries_present',all(x in results for x in critical),[x for x in critical if x not in results])
check('methods_model_and_nan_disclosure',all(x in methods for x in ['Q25 严格小于 Q75',
      '单臂算式为 NaN','group','glm.fit','20,000','99,999','type-7']),
      [x for x in ['Q25 严格小于 Q75','单臂算式为 NaN','group','glm.fit','20,000','99,999','type-7'] if x not in methods])
check('figure_donor_units_and_legacy_histology',all(x in captions for x in ['供者','百分点','0110','PDAC297','H0','HS']),
      'captions identify donors, units, HOLD and legacy label')
check('discussion_cannot_attribute_cancer_causation','无法识别由癌种造成的效应差异' in discussion,
      'explicit study/cancer confounding limitation')
claim_ids = set(review['结论编号'])
result_claims = set(re.findall(r'C\d{3}',results))
check('results_claim_ids_exist',result_claims.issubset(claim_ids),sorted(result_claims-claim_ids))
check('human_verification_not_overclaimed',all('工作稿' in x for x in [results,methods,discussion]) and
      '研究者待核验' in (task/'缺口与待确认清单.md').read_text(encoding='utf-8'), 'AI checks are not researcher signoff')

summary={'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
         'status':'PASS' if all(c['pass'] for c in checks) else 'FAIL',
         'n_checks':len(checks),'checks':checks,
         'scope':'static file, source, existing-value and citation checks only; not scientific validation',
         'human_scientific_review':'PENDING','release_scientific_gate':'unchanged'}
(task/'checks/final_audit.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
if summary['status']!='PASS':raise SystemExit(1)
