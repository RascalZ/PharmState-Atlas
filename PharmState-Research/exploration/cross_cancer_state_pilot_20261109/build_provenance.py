"""Record real sources, versions, skill use and reproducible commands; no analysis."""
from run_scores import R,P,B,sha,save,plans
import json,datetime,sys,platform
import pandas as pd,numpy as np,scipy,h5py,anndata
X=B/'exploration/pdac_predicted_sr_20261105';A=B/'eligibility/r1_input_completion_20261105';V=B/'scoring/signature_validation_20261105'
paths=[P/'AGENTS.md',B/'README.md',B/'current_repair_release.json',B/'cohort/eligibility_errata_20261104.json',A/'input_release.json',A/'group_registry.csv',X/'protocol.json',X/'assets/drug_signatures.json',X/'assets/state_programs.json',X/'prepare_groups.py',X/'patient_summaries.py',X/'summaries/patient_paired_effects.csv',X/'summaries/patient_effect_statistics.csv',V/'run_scoring.py',V/'score_ucell.R',B/'exploration/pdac_r4_source_matched_controls_20261106/decision.json',B/'progress/cross_cancer_state_handoff_20261109/执行指令_交给1106-1.md',P/'NEW/manifests/benchmark_GSE202263_sample_crosswalk.csv',P/'NEW/data/confirmed/GSE173278/pdo_samples.csv',P/'NEW/data/confirmed/GSE141946/pdo_samples.csv',P/'NEW/data/confirmed/GSE173278/source/GSE173278_scRNAseq_filtered_cells_metadata.csv.gz',B/'eligibility/r1_five_20261105_review/sources/PMC7556703.txt',B/'identity/cells/sources/GSE173278_family.soft.txt',B/'identity/cells/sources/GSE141946_family.soft.txt',B/'supervision/POLICY.md',B/'supervision/registry.json',B/'supervision/scripts/CLI_USAGE.md']
for fn in ['beyondcell_R_objects.R','beyondcell_Score.R']:paths.append(B/'eligibility/signature_scoring_review_20261105/sources'/fn)
for p in (A/'inputs').rglob('*validation*.json'):paths.append(p)
for p in (B/'manuscript/r1_r4_results_integration_20261109').glob('*.md'):paths.append(p)
sources=[{'path':str(p),'sha256':sha(p),'bytes':p.stat().st_size,'role':'existing_local_source_read_or_referenced','hash_checked_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'retrieval':'existing local source; original retrieval in its prior receipt, not redownloaded here'} for p in paths if p.exists()]
for a in json.loads((R/'metadata/axis_preflight.json').read_text(encoding='utf-8')):
 if 'path' in a:sources.append({'path':a['path'],'sha256':a['source_sha256'],'bytes':__import__('pathlib').Path(a['path']).stat().st_size,'role':'immutable_input_matrix_checked_at_preflight'})
pd.DataFrame(sources).to_csv(R/'来源清单.csv',index=False,encoding='utf-8-sig')
save(R/'metadata/targeted_external_checks.json',{'access_date':'2026-11-09','scope':'only identity/culture metadata and required software citation, no new biological mechanism evidence','sources':[{'url':'https://doi.org/10.1016/j.ccell.2022.02.016','status':'direct fetch 403; primary publisher search-index text retrieved','fields':['first generation 17-55 days','57 PDE groups 35395 cells','Foothills Medical Centre Calgary recruitment','Matrigel EGF FGF culture']},{'url':'https://pubmed.ncbi.nlm.nih.gov/35303420/?dopt=Abstract','status':'primary metadata and affiliations retrieved','fields':['publication identity and DOI']},{'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC7556703/','status':'live browser challenge; existing official local full text used','local_source':str(B/'eligibility/r1_five_20261105_review/sources/PMC7556703.txt'),'fields':['Pennsylvania hospital recruitment','three scRNA donors and timepoints','GBO medium']},{'url':'https://arxiv.org/abs/2609.00065','status':'verified v2, no published replacement listed','purpose':'software citation only'}]})
refs=[]
for row in plans.to_dict('records'):
 unit=R/'units'/row['unit_id'];rec={'dataset_id':row['dataset_id'],'unit_id':row['unit_id'],'donor_id':row['donor_id'],'registered_cells':row['n_cells'],'stratum':row['stratum']}
 if row['dataset_id']=='Krieger2021_PDAC':
  sid=row['source_specimen'];p=V/'inputs'/sid/'cell_scores.csv.gz';l=X/'by_PDO'/sid/'cell_prediction_labels.csv.gz';rec.update(status='REUSED_NO_NEW_SCORE_OR_LABELS',score_path=str(p),score_sha256=sha(p),label_path=str(l),label_sha256=sha(l),label_subset='tail_fraction == 0.25; 11 signatures x 2 methods; old other thresholds not used')
 elif (unit/'scored.json').exists():
  p=unit/'scores_labels.csv.gz';rec.update(status='NEW_FIXED_ADAPTER',score_path=str(p),score_sha256=sha(p),label_path=str(p),label_sha256=sha(p),label_subset='ucell_signed_label and bcs_label; each cell x 11 signatures')
 else:rec.update(status='HOLD_NOT_SCORED',reason=row['pre_score_hold'],score_path='',score_sha256='',label_path='',label_sha256='',label_subset='not generated; see metadata unit plan')
 refs.append(rec)
pd.DataFrame(refs).to_csv(R/'评分与标签来源清单.csv',index=False,encoding='utf-8-sig')
actual=[('statistical-analysis','primary','independent donors, strata, paired effects, bootstrap/sign flip, complete multiplicity families',['references/test_selection_guide.md','references/assumptions_and_diagnostics.md']),('anndata','support','H5AD backing, axes, raw scale and sparse reading',['references/io_operations.md']),('get-available-resources','support','executed detector; bounded sequential resource plan',[]),('database-lookup','support','targeted GEO and primary-paper metadata provenance',['references/retrieval-contract.md','references/geo.md']),('scientific-visualization','figure_primary','honest uncertainty, donor points, missing/HOLD and redundant direction encoding',['references/publication_guidelines.md','references/color_palettes.md'])]
actual.append(('scientific-writing','report_primary','evidence-bound first-round Chinese report, no submission-ready or human-verification claim',['references/evidence_workflow.md','references/figures_tables.md']))
skill=[]
for name,role,use,files in actual:
 folder=P/'.agents/skills'/name;sf=folder/'SKILL.md';skill.append({'name':name,'role_for_its_step':role,'path':str(sf),'sha256':sha(sf),'actual_use':use,'read_references':[{'path':str(folder/f),'sha256':sha(folder/f)} for f in files]})
save(R/'实际技能与验收.json',{'recorded_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'skills':skill,'read_but_not_used_as_implementation':['matplotlib: inspected, not installed in retained environment; R base graphics used instead, no package installation'],'supervision_exception':'current branch is not registered; no impersonation or registry extension; equivalent local records only; explicit user prohibition on Feishu/other chats respected','numerical_acceptance':'see 评分适配核对.json and checks.json; no efficacy acceptance','software_citation':'Kassis T, Agarwal V, He Y, Patel D, Brueckner AM. Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents. 2026. doi:10.48550/arXiv.2609.00065; arXiv v2 verified 2026-11-09; software provenance only'})
save(R/'checks/software_versions.json',{'Python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'anndata':anndata.__version__,'h5py':h5py.__version__,'R':'4.4.0 existing','UCell':'2.8.0 existing','Beyondcell_source_commit':'30d986a3353bc8c9d7c57d25d820ef683f1656a9','environment_upgraded':False})
commands='''# 复跑与接续说明

从本任务目录运行；所有产物写在本任务目录，原始矩阵、旧评分和 release 只读。完整重跑应复制任务脚本和冻结文件到新的输出目录，或保留原目录中完成回执进行接续；不要删除旧结果后覆盖。`freeze_design.py` 拒绝覆盖现有 protocol；`run_scores.py` 和 `run_states.py` 按完成回执跳过已完成单位。

```powershell
$taskDir = 'F:\\课题\\类器官数据\\01_分析型文章与PharmState Atlas\\PharmState-Research\\exploration\\cross_cancer_state_pilot_20261109'
$taskPython = 'F:\\课题\\类器官数据\\NEW\\runtime\\cadrres\\venv\\Scripts\\python.exe'
Set-Location -LiteralPath $taskDir
& $taskPython -X utf8 "$taskDir\\run_scores.py" adapt
& $taskPython -X utf8 "$taskDir\\run_scores.py" score
& $taskPython -X utf8 "$taskDir\\run_states.py"
& $taskPython -X utf8 "$taskDir\\assemble_evidence.py"
& 'D:\\Env\\R-4.4.0\\bin\\Rscript.exe' 'plot_first_round.R'
& $taskPython -X utf8 "$taskDir\\audit_first_round.py"
& $taskPython -X utf8 "$taskDir\\build_provenance.py"
```

`coverage_decision.json` 与 `resource_decision.json` 是真实用户决定，不由脚本生成新授权。预算从 `checks/runtime_start.json` 记录的本轮首次运行起算；未来新轮次需另行记录，不通过修改时间戳假装旧任务续跑。

本轮仅新增固定评分适配、四程序表达值与供者关联；未调用全基因差异、富集、随机对照、留一、训练、SQL、飞书或其他会话工具。来源哈希见来源清单及逐单位回执。
'''
(R/'复跑命令.md').write_text(commands,encoding='utf-8')
print('PROVENANCE_WRITTEN',len(sources),'sources',len(refs),'unit references')
