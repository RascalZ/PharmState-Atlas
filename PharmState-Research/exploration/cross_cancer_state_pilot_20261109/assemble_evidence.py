"""Complete readouts, qualification and provenance from existing first-round tables."""
from run_scores import R,P,B,cfg,sigs,plans,sha,save
import pandas as pd,numpy as np,json,datetime,itertools
E=pd.read_csv(R/'跨研究_药物_状态_证据表.csv');D=pd.read_csv(R/'tables/donor_effects.csv');U=pd.read_csv(R/'tables/unit_effects_all_planned.csv')
primary=[s['signature_id'] for s in sigs if s['primary_for_drug']]
dataset_order=['Krieger2021_PDAC','GSE173278','GSE141946','GSE202263','GSE120065'];short=['PDAC','GBM173','GBM141','HGSC','CRC']
qualification=[]
for ds in dataset_order:
 a=plans[plans.dataset_id==ds];ma=a[a.is_main];e=E[(E.dataset_id==ds)&E.is_main&E.primary_signature&(E.version=='common_raw4')];su=U[(U.dataset_id==ds)&U.is_main&U.signature_id.isin(primary)&(U.version=='common_raw4')];u=su.drop_duplicates(['unit_id','signature_id','method'])
 q={'dataset_id':ds,'short_name':short[dataset_order.index(ds)],'role':a.role.iloc[0],'total_donors':a.donor_id.nunique(),'registered_culture_units':len(a),'registered_cells':int(a.n_cells.sum()),'main_condition_donors':ma.donor_id.nunique(),'main_condition_units':len(ma),'main_condition_cells':int(ma.n_cells.sum()),'primary_count_eligible_donors':ma[ma.pre_score_hold==''].donor_id.nunique(),'final_main_donors_min':int(e.n_eligible_donors.min()),'final_main_donors_max':int(e.n_eligible_donors.max()),'main_groupable_units_min':int(e.n_eligible_units.min()),'main_groupable_units_max':int(e.n_eligible_units.max()),'main_S_cells_min':int(e.n_S_cells.min()),'main_S_cells_max':int(e.n_S_cells.max()),'main_R_cells_min':int(e.n_R_cells.min()),'main_R_cells_max':int(e.n_R_cells.max()),'model':a.model.iloc[0],'scale':a.scale.iloc[0],'repeated_units':'separate unit grouping then equal-unit donor mean within condition','eligibility_scope':'input acceptance is not scientific validation','main_inference_status':'donor inference possible, per-combination eligibility applies' if e.n_eligible_donors.max()>=6 else ('descriptive only' if e.n_eligible_donors.max() else 'HOLD'),'limits':e.composition_technical_limits.iloc[0],'old_release_gate':'unchanged HOLD; no production'}
 q['registered_source_specimen_labels']=a.source_specimen.nunique();q['unit_definition']='registered PDO/PDE culture-source unit, not independent patient or necessarily a distinct PDO line';q['pre_score_exclusion_reasons']=';'.join(sorted(set(x for x in a.pre_score_hold if x)));q['condition_identity_details']=' | '.join(sorted(set(a.condition_detail)));q['allowed_use']='metadata and method-boundary review only; scoring and state comparisons HOLD' if ds=='GSE120065' else 'relative predicted grouping and four expression-state associations only, subject to per-combination gates'
 scored=[r for r in a.to_dict('records') if (R/'units'/r['unit_id']/'states_complete.json').exists()];q['scored_or_reused_units']=len(scored);q['scored_or_reused_input_cells']=int(sum(r['n_cells'] for r in scored));q['S_R_counts_not_patient_burden']='fixed within-unit tails, not resistance burden';qualification.append(q)
Q=pd.DataFrame(qualification);Q.to_csv(R/'五套数据分工与资格表.csv',index=False,encoding='utf-8-sig');Q.to_csv(R/'tables/eligibility_plot.csv',index=False)
# Compare original and input-removed versions by key; every source/method/program retained.
key=['dataset_id','stratum','is_main','signature_id','method','program'];cols=key+['mean_S_minus_R','n_eligible_donors','n_positive','n_negative','CI95_low','CI95_high','new_family_BH_q','inference_status']
sens=E[E.version=='common_raw4'][cols].merge(E[E.version=='common_raw4_remove_all11'][cols],on=key,suffixes=('_common','_no_input'),validate='one_to_one');sens['mean_sign_retained']=np.where(sens.mean_S_minus_R_common.notna()&sens.mean_S_minus_R_no_input.notna(),np.sign(sens.mean_S_minus_R_common)==np.sign(sens.mean_S_minus_R_no_input),None);sens.to_csv(R/'tables/input_removal_sensitivity.csv',index=False)
# Main-study candidate qualification follows interpretation_rules.json, no data-panel selection.
obs=[]
for s in [s for s in sigs if s['primary_for_drug']]:
 for pr in cfg['programs']['names']:
  z=E[(E.signature_id==s['signature_id'])&(E.program==pr)&E.is_main&E.dataset_id.isin(['Krieger2021_PDAC','GSE173278'])];assert len(z)==8
  tests=(z.n_eligible_donors>=6)&z.new_family_BH_q.le(.05)&((z.CI95_low>0)|(z.CI95_high<0));sg=z.groupby('dataset_id').mean_S_minus_R.apply(lambda a:set(np.sign(a.dropna())));within=all(len(v)==1 and 0 not in v for v in sg)
  directions={ds:','.join(str(int(x)) for x in v) for ds,v in sg.items()};good=bool(tests.all() and within);same=within and len(set(directions.values()))==1
  rec={'drug':s['measured_drug'],'signature_id':s['signature_id'],'source':s['study'],'program':pr,'classification':('qualified_common_candidate' if same else 'qualified_study_difference_clue') if good else 'exploratory_not_qualified','n_passed_requirements':int(tests.sum()),'n_required_combinations':8,'minimum_donor_support_fraction':float((z.same_as_mean_direction/z.n_eligible_donors).min()),'worst_family_q':float(z.new_family_BH_q.max()),'PDAC_signs':directions['Krieger2021_PDAC'],'GBM173_signs':directions['GSE173278'],'reason_if_not_qualified':'one or more method/input versions lacks donor n, CI or fixed-family q support, or direction varies' if not good else ''}
  for ds in ['GSE141946','GSE202263']:
   v=E[(E.dataset_id==ds)&E.is_main&(E.signature_id==s['signature_id'])&(E.program==pr)];rec[ds+'_descriptive_signs']=';'.join(f'{x.method}/{x.version}:{np.sign(x.mean_S_minus_R):g},+{x.n_positive}/-{x.n_negative},n={x.n_eligible_donors}' for x in v.itertuples())
  alts=E[E.is_main&(E.drug==s['measured_drug'])&~E.primary_signature&(E.program==pr)&(E.version=='common_raw4')];rec['source_alternatives']='not_tested_no_alternative' if alts.empty else ';'.join(f'{x.dataset_id}/{x.signature_source}/{x.method}:mean={x.mean_S_minus_R:.5g},+{x.n_positive}/-{x.n_negative},n={x.n_eligible_donors}' for x in alts.itertuples());obs.append(rec)
O=pd.DataFrame(obs);O.to_csv(R/'tables/all24_observation_qualification.csv',index=False)
# Explicit descriptive cross-study matrix; it introduces no between-study test.
pairs=[]
for (sid,m,pr,ver),a in E[E.is_main].groupby(['signature_id','method','program','version']):
 a=a.set_index('dataset_id')
 for da,db in itertools.combinations(dataset_order,2):
  x,y=a.loc[da],a.loc[db];valid=x.n_eligible_donors>0 and y.n_eligible_donors>0
  state='HOLD_missing_grouped_donors' if not valid else ('same_observed_direction' if np.sign(x.mean_S_minus_R)==np.sign(y.mean_S_minus_R) else 'different_observed_direction')
  pairs.append({'study_A':da,'study_B':db,'signature_id':sid,'method':m,'program':pr,'version':ver,'n_A':x.n_eligible_donors,'n_B':y.n_eligible_donors,'effect_A':x.mean_S_minus_R,'effect_B':y.mean_S_minus_R,'positive_A':x.n_positive,'negative_A':x.n_negative,'positive_B':y.n_positive,'negative_B':y.n_negative,'comparison':state,'grade':'descriptive_small_n_check' if valid and min(x.n_eligible_donors,y.n_eligible_donors)<6 else ('donor_supported_studies_check_full_method_input_rules' if valid else 'not_comparable'),'between_study_P':'not_tested_not_identifiable_as_cancer_effect'})
pd.DataFrame(pairs).to_csv(R/'tables/study_pair_direction_matrix.csv',index=False)
# Technical/composition/label-stability descriptive donor summaries, never cell P values.
T=pd.read_csv(R/'tables/technical_associations.csv.gz');TD=T.groupby(['dataset_id','stratum','is_main','donor_id','signature_id','method','feature'],as_index=False).agg(mean_unit_rho=('rho','mean'),mean_unit_S_minus_R=('S_minus_R','mean'),n_units=('unit_id','size'));TD.to_csv(R/'tables/donor_technical_background.csv',index=False)
A=pd.read_csv(R/'tables/label_agreement.csv.gz');AD=A.groupby(['dataset_id','stratum','is_main','donor_id','kind','signature_id','reference_signature_id','method'],as_index=False).agg(mean_unit_score_rho=('score_rho','mean'),mean_unit_S_jaccard=('S_jaccard','mean'),mean_unit_R_jaccard=('R_jaccard','mean'),n_units=('unit_id','size'));AD.to_csv(R/'tables/donor_label_stability.csv',index=False)
# For cell types absent from a unit: observed zero category, not missing expression.
C=pd.read_csv(R/'tables/composition.csv.gz');expanded=[]
for ds,c in C.groupby('dataset_id'):
 cats=sorted(c.author_cell_type.unique())
 for keys,a in c.groupby(['stratum','is_main','donor_id','unit_id','signature_id','method','label'],sort=False):
  n=int(a.n_cells.iloc[0]);known=a.set_index('author_cell_type')
  for cat in cats:expanded.append(dict(zip(['stratum','is_main','donor_id','unit_id','signature_id','method','label'],keys))|{'dataset_id':ds,'author_cell_type':cat,'fraction':float(known.loc[cat,'fraction']) if cat in known.index else (0. if n else np.nan),'n_cells':n})
CD=pd.DataFrame(expanded).groupby(['dataset_id','stratum','is_main','donor_id','signature_id','method','label','author_cell_type'],as_index=False).agg(mean_unit_fraction=('fraction','mean'),n_units=('unit_id','size'));CD.to_csv(R/'tables/donor_composition_background.csv',index=False)
adapt={'interpretation':'numerical adapter acceptance only, not drug response validation','score_checks':[json.loads((R/'adaptation'/ds/'checks.json').read_text(encoding='utf-8')) for ds in ['GSE173278','GSE141946','GSE202263']],'program_checks':json.loads((R/'checks/program_adapter_check.json').read_text(encoding='utf-8')),'author_process_issue':'All reference numerical outputs were complete and matched Python, including missing masks. Seurat-only loading also exits with Windows access violation. Official UCell and production-of-task Python formula runs exit normally. Do not claim clean author-script execution.','PDAC':'scores/labels reused, source paths and hashes in each unit receipt','CRC':'HOLD; no scoring attempted'}
save(R/'评分适配核对.json',adapt)
save(R/'checks/evidence_assembly.json',{'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'n_qualification_rows':len(Q),'n_observation_rows':len(O),'candidate_classifications':O.classification.value_counts().to_dict(),'four_programs_all_six_drugs_all_alternatives_retained':True})
print(Q[['dataset_id','final_main_donors_min','final_main_donors_max','main_groupable_units_min','main_groupable_units_max']].to_string(index=False));print(O[['drug','program','classification','n_passed_requirements','worst_family_q']].to_string(index=False))
