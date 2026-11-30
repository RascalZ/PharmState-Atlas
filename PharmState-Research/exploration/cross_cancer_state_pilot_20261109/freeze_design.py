"""Freeze metadata-only design. No scores or state associations are computed."""
from pathlib import Path
import sys,json,hashlib,datetime,shutil
R=Path(__file__).resolve().parent;P=R.parents[2];B=P/'PharmState-Research'
sys.path[:0]=[str(B/'expression/GSE217956/.validation_deps'),str(B/'expression/GSE217956/.scipy_compat')]
import pandas as pd
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8388608),b''):h.update(b)
 return h.hexdigest()
def save(p,o):Path(p).write_text(json.dumps(o,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
assert not (R/'protocol.json').exists(),'Frozen protocol already exists; do not overwrite'
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
X=B/'exploration/pdac_predicted_sr_20261105';A=B/'eligibility/r1_input_completion_20261105'
for src,name in [(X/'assets/drug_signatures.json','drug_signatures.json'),(X/'assets/state_programs.json','original_state_programs.json')]:shutil.copyfile(src,R/'assets'/name)
g=pd.read_csv(A/'group_registry.csv').fillna('');h=pd.read_csv(P/'NEW/manifests/benchmark_GSE202263_sample_crosswalk.csv').fillna('').set_index('group_id')
rows=[]
for a in g.to_dict('records'):
 ds=a['dataset_id'];a['unit_id']=a['group_id'].replace('::','__');a['baseline']='characterisation_no_ex_vivo_drug_arm_documented';a['condition_detail']='';a['pre_score_hold']=''
 if ds=='Krieger2021_PDAC':
  a.update(stratum='PDAC_pilot_baseline',is_main=True,model='epithelial_PDO',scale='raw_UMI',condition_detail='author chemotherapy NO; passage unrecorded in accepted registry; already-viewed pilot',role='reuse_existing_scores_labels')
 elif ds=='GSE173278':
  a.update(stratum='GBM173_'+a['patient_condition']+'_firstgen',is_main=a['patient_condition']=='primary',model='Matrigel_PDE_with_EGF_FGF',scale='raw_UMI',condition_detail='first generation, study range 17–55 days; exact unit day unavailable; regional explants kept separate',role='GBM_main_comparison')
 elif ds=='GSE141946':
  a.update(stratum='GBM141_'+a['culture_timepoint'],is_main=a['culture_timepoint']=='2wk',model='suspension_GBO_no_exogenous_EGF_FGF_no_Matrigel',scale='raw_UMI',condition_detail='author timepoint '+a['culture_timepoint']+'; clinical pretreatment not resolved for these donors',role='independent_study_direction_only')
 elif ds=='GSE202263':
  z=h.loc[a['group_id']];phase=z['patient_treatment_phase'];main=phase=='Treatment-naive'
  st='HGSC_primary' if main else ('HGSC_relapse2' if 'relapse_2' in a['patient_condition'] else 'HGSC_postNACT')
  a.update(stratum=st,is_main=main,model='epithelial_PDO_author_cancer_subset',scale='raw_UMI',condition_detail=phase+'; '+str(z['GSM_tissue'])+'; '+str(z['identity_caveat'])+'; passage as native prefix',role='limited_expansion')
  if 'EOC540' in a['group_id']:a['pre_score_hold']='sample_title_individual_conflict;'
 else:a.update(stratum='CRC_TPM_HOLD',is_main=True,model='CRC_organoid',scale='TPM',condition_detail='all units 88 cells; no TPM adapter',role='eligibility_boundary');a['pre_score_hold']='TPM_no_UMI_adapter;'
 if a['n_cells']<400:a['pre_score_hold']+='fewer_than400_registered_cells'
 a['attempt_scoring']=ds not in ['Krieger2021_PDAC','GSE120065'] and not a['pre_score_hold']
 rows.append(a)
units=pd.DataFrame(rows);units.to_csv(R/'metadata/unit_plan.csv',index=False,encoding='utf-8-sig')
fixtures={}
for ds in ['GSE173278','GSE141946','GSE202263']:
 fixtures[ds]=units[(units.dataset_id==ds)&units.is_main&units.attempt_scoring].sort_values('group_id').iloc[0].unit_id
cfg={'task':'cross_cancer_state_pilot_20261109','frozen_utc':now,'design_stage':'before_new_state_associations','previous_PDAD_pilot_already_viewed':True,
 'question':'不同癌种PDO中，固定预测分组对应哪些共同或不同的生物学状态','source_release_gate_unchanged':'HOLD_FOR_SCIENTIFIC_VALIDATION; no production',
 'signatures':{'file':'assets/drug_signatures.json','sha256':sha(R/'assets/drug_signatures.json'),'n':11,'n_primary':6,'main_source_priority':'CTRP > GDSC > PRISM, fixed existing flags','source_alternatives':'all five; absent alternative = untested','clinical_indication_assumed':False},
 'score':{'methods':['ucell_signed','bcs'],'primary':'ucell_signed','UCell_version':'2.8.0','UCell_maxRank':1500,'UCell_ties':'average','UCell_signed':'up minus down, no clipping','min_unique_exact_genes_each_arm':200,'min_detected_up_plus_down_per_cell':50,'BCS':'existing unscaled author formula on log1pCP10k, sample SD, rounded 2 decimals; both missing remains NA','zero_is_not_resistance':True,'ambiguous_symbols':'exclude from gene sets; retain all original rows for UMI total and rank background'},
 'grouping':{'unit':'single registered source/culture unit, before donor aggregation','tail_fraction':0.25,'quantile':'linear','strict_tails':True,'ties':'boundary_tie, never split','min_finite_cells':400,'min_distinct':4,'min_cells_each_tail':100,'rules_reference':str(X/'prepare_groups.py'),'CRC':'not scored; no lowering thresholds'},
 'programs':{'original_file':'assets/original_state_programs.json','fixed_lists':'assets/proposed_program_gene_sets.json','fixed_lists_sha256':sha(R/'assets/proposed_program_gene_sets.json'),'main_version':'common_raw4','sensitivity_version':'common_raw4_remove_all11','score':'mean log1p(raw UMI * 10000 / all-native-feature total UMI)','native_version':'reported as coverage only; PDAC values reuse where gene list is identical','coverage_gate':'PENDING_RESEARCHER_CONFIRMATION; no state associations until coverage_decision.json authorizes','zero_variance_gate':'finite program variance <= 1e-12 in either tail => HOLD, numerical degeneracy safeguard only; report nonzero fraction and SD without inventing biological coverage cutoff','names':{'cycle_program':'周期相关表达程序','EMT_program':'间质样相关表达程序','hypoxia_program':'缺氧相关表达程序','apoptosis_program':'凋亡相关表达程序'}},
 'strata':units[['dataset_id','stratum','is_main']].drop_duplicates().to_dict('records'),'unit_plan_sha256':sha(R/'metadata/unit_plan.csv'),
 'donor_effect':'equal-weight average of separately computed eligible unit S-minus-R effects within fixed condition stratum; no cross-condition averaging; retain all unit effects and excluded reasons',
 'inference':{'minimum_independent_donors':6,'effect':'unweighted donor mean of S-minus-R','bootstrap_replicates':20000,'interval':'2.5th/97.5th percentile of resampled donor mean, NOT cell nor random-control interval','bootstrap_seed':'20261109 plus first8 SHA256 digits of comparison key; stable ordering','sign_flip':'exact two-sided mean, enumerate all 2^n signs; abs>=observed-1e-14','small_n':'donor dots, sign support, min/max only; p/CI NA','old_PDAD_statistics':'reuse exact old estimates/CI/p only when gene lists and donor effects identical; new BH stored separately'},
 'multiplicity':{'main_ucell':'5 fixed main studies x 6 drugs x 4 programs = 120 slots','main_bcs':'separate 120 slots','alternative_sources':'5 main studies x 5 alternative signatures x 2 methods x 4 programs = 200 slots','no_input':'5 main studies x 11 signatures x 2 methods x 4 programs = 440 slots','background_strata':'descriptive only, no p/CI; never promoted if stronger','method':'BH; p=1 placeholder only for untestable planned slots, actual p remains NA; full predefined slots retained','alpha':0.05},
 'auxiliary':'unit-internal Spearman drug score versus four program scores, log1pUMI and detected genes; no cell-based p; equal-unit donor descriptive aggregation; author cell types as contextual proportions only, no new classifier',
 'adaptation':{'units':fixtures,'selection':'first lexicographic registered group with main condition and >=400 cells, before effects','fixture':'12 evenly spaced positions across fixed original cell axis; plus all-zero and one-arm detection safeguards','checks':['exact axes and nonnegative integer UMI','official UCell vs independent rank formula, atol1e-12','unmodified author BCS vs existing Python formula, atol0.0051 with eligibility masking','strict label rules and zeros/NA handling','program sparse result vs direct dense formula; gate pending approval'],'pass_means':'implementation only; does not validate drug response'},
 'resources':{'workers':1,'native_threads':1,'R_chunk_cells':100,'read_gene_block':256,'target_peak_GiB':2,'disk_budget_GiB':8,'wall_budget_hours':3,'start_at':'first adaptation run','policy':'sequential, save receipts, stop at budget and report affected comparisons HOLD; no unapproved extension','available_memory_at_design_MiB':2770,'free_disk_GiB':235.66},
 'stop':'complete first-round evidence matrix and four figures; no DE/enrichment/random controls/training/production/Feishu/other-chat messages/second round'}
save(R/'protocol.json',cfg);save(R/'checks/protocol_freeze.json',{'utc':now,'protocol_sha256':sha(R/'protocol.json'),'unit_plan_sha256':sha(R/'metadata/unit_plan.csv'),'new_associations_computed':False,'coverage_approval_pending':True})
save(R/'logs/activity.json',{'started_recorded_utc':now,'identity':'current branch, not in project supervision allowlist; no ID impersonation or enrollment','supervisor_cli':'not invoked: current session not registered; local equivalent record retained','notifications':'disabled by explicit user instruction; no Feishu modification or message','skills':[{'name':'statistical-analysis','path':str(P/'.agents/skills/statistical-analysis/SKILL.md'),'role':'primary','actual_use':'donor unit, fixed strata, bootstrap, sign flip, multiplicity and interpretation'},{'name':'anndata','path':str(P/'.agents/skills/anndata/SKILL.md'),'role':'support','actual_use':'read-only backed H5AD axes, scale and mapping checks'},{'name':'get-available-resources','path':str(P/'.agents/skills/get-available-resources/SKILL.md'),'role':'support','actual_use':'resource detector executed and bounded sequential resource plan'},{'name':'database-lookup','path':str(P/'.agents/skills/database-lookup/SKILL.md'),'role':'support','actual_use':'targeted official GEO metadata and primary paper provenance; no broad dataset collection'}],'acceptance':'metadata axes PASS; input coverage decision pending; no efficacy validation claimed'})
print(json.dumps({'freeze':sha(R/'protocol.json'),'adaptation_units':fixtures,'units_to_score':units.attempt_scoring.sum().item(),'strata':units.groupby(['dataset_id','stratum']).n_cells.agg(['size','sum']).reset_index().to_dict('records')},ensure_ascii=False,indent=2))
