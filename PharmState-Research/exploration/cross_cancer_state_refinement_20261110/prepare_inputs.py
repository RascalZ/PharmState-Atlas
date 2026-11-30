"""Read-only source/key checks and retained inputs; no new associations or fitting."""
from common import *
import shutil
for d in ['checks','metadata','inputs','support','models','tables','figures','logs']: (R/d).mkdir(exist_ok=True)
assert not (R/'protocol.json').exists(),'Do not overwrite frozen protocol'
if not (R/'checks/task_start.json').exists():save(R/'checks/task_start.json',{'utc':now(),'epoch':time.time()})
log('input_review_started',primary_skill='statistical-analysis',support_skill='get-available-resources',supervision='local record; this branch not enrolled; no external notifications')
manifest=pd.read_csv(OLD/'交付文件清单.csv');oldhash={str(Path(x.path)).lower():x.sha256 for x in manifest.itertuples()}
sources={};checks=[]
def source(p,role):
 p=Path(p);h=sha(p);old=oldhash.get(str(p).lower());assert old is None or old==h,('prior_source_changed',p)
 sources[str(p)]={'path':str(p),'sha256':h,'bytes':p.stat().st_size,'role':role,'matched_prior_manifest':old is not None};return p
for f in ['AGENTS.md']:source(P/f,'project instructions')
for f in ['README.md','current_repair_release.json','cohort/eligibility_errata_20261104.json','supervision/POLICY.md','supervision/registry.json','supervision/status.md','progress/cross_cancer_state_refinement_handoff_20261110/执行指令_交给1110-1.md']:source(B/f,'entry and bounded authorization')
prior=['首轮结论与下一步.md','四程序主面板完整阅读表.md','五套数据分工与资格表.csv','protocol.json','方案.md','coverage_decision.json','interpretation_rules.json','跨研究_药物_状态_证据表.csv','tables/all24_observation_qualification.csv','metadata/unit_plan.csv','assets/drug_signatures.json','assets/proposed_program_gene_sets.json','tables/donor_effects.csv','tables/donor_technical_background.csv','tables/donor_composition_background.csv','tables/donor_label_stability.csv','tables/input_removal_sensitivity.csv','run_states.py','评分与标签来源清单.csv']
for f in prior:source(OLD/f,'prior evidence read; do not change')
sigs=json.loads((OLD/'assets/drug_signatures.json').read_text(encoding='utf-8'))
for sid,(drug,study) in SIGS.items():
 a=[s for s in sigs if s['signature_id']==sid];assert len(a)==1 and a[0]['measured_drug']==drug and a[0]['study']==study and a[0]['primary_for_drug'] is True
save(R/'metadata/selected_signatures.json',[s for s in sigs if s['signature_id'] in SIGS])
genes=json.loads((OLD/'assets/proposed_program_gene_sets.json').read_text(encoding='utf-8'));save(R/'metadata/fixed_program_gene_sets.json',genes)
oldE=pd.read_csv(OLD/'跨研究_药物_状态_证据表.csv');oldQ=pd.read_csv(OLD/'tables/all24_observation_qualification.csv');assert len(oldQ)==24 and oldQ.classification.eq('exploratory_not_qualified').all()
overview=oldE[oldE.is_main&oldE.primary_signature&(oldE.version==VERSIONS[0])].copy()
overview['first_round_24_candidate_result']='0/24; unchanged; not re-tested with a smaller family'
alts=[]
for z in overview.itertuples():
 a=oldE[oldE.is_main&~oldE.primary_signature&(oldE.version==VERSIONS[0])&(oldE.dataset_id==z.dataset_id)&(oldE.drug==z.drug)&(oldE.method==z.method)&(oldE.program==z.program)]
 alts.append(json.dumps(a[['signature_id','signature_source','mean_S_minus_R','n_eligible_donors','CI95_low','CI95_high','new_family_BH_q']].replace({np.nan:None}).to_dict('records'),ensure_ascii=False,allow_nan=False))
overview['all_existing_alternative_source_results']=alts;overview.to_csv(R/'既有六药四状态总览.csv',index=False,encoding='utf-8-sig');overview.to_csv(R/'tables/prior_overview.csv',index=False)
(R/'首轮观察整理.md').write_text('''# 首轮观察整理

原24个候选全部未达到首轮完整门槛；原P、区间和q不重新计算。完整六药、四状态、两方法总览保留240行，包括CRC及小样本未检验项；替代来源数值附在每行，不据来源择优。

共同方向：固定厄洛替尼主签名的S组周期较低，伊立替康与奥沙利铂较高；两方法PDAC均12/12、主要GBM均7/7同向，两个小研究各3/3。该共同周期观察保留，不以M2结果作为其有效性的前提。奥沙利铂同时伴随其他三程序较低，需要检验是否在周期相近时仍有信息，不能预先称四项机制。

研究/方法分歧：5-FU在PDAC与GBM研究均值方向不同，HGSC还存在方法分歧；紫杉醇PDAC的Beyondcell周期支持弱于UCell。不能把显著性不同直接写成癌种不同。首轮输入移除大多保留均值符号，但细胞成员与签名来源仍不稳定。

证据不足：GBM141和HGSC仅方向描述，CRC继续HOLD。恶性身份、临床背景和培养可比性缺失保留。首轮未检验的项目不是阴性。

本轮是在看过上述结果后按用户指令选择三主签名的定向探索，既不是盲法预注册，也不是独立队列验证。
''',encoding='utf-8')
units=pd.read_csv(OLD/'metadata/unit_plan.csv').fillna('');units=units[units.is_main&units.dataset_id.isin(STUDIES)].sort_values(['dataset_id','unit_id']).copy();units['input_file']=''
for ix,row in units.iterrows():
 budget();uid=row.unit_id;folder=OLD/'units'/uid;dest=R/'inputs'/uid;dest.mkdir(exist_ok=True)
 if row.pre_score_hold:continue
 progpath=source(folder/'program_scores.csv.gz','fixed old eight program columns');pg=pd.read_csv(progpath);assert not pg.cell_id.duplicated().any();cells=pg.cell_id.tolist();assert len(pg)==row.n_cells
 receipt=json.loads(source(folder/'states_complete.json','prior complete receipt').read_text(encoding='utf-8'))
 for z in receipt['sources']:assert sha(z['path'])==z['sha256']
 if row.dataset_id=='Krieger2021_PDAC':
  base=B/'exploration/pdac_predicted_sr_20261105/by_PDO'/row.source_specimen
  ann=pd.read_csv(source(base/'cell_annotations.csv.gz','PDAC original annotations'));lab=pd.read_csv(source(base/'cell_prediction_labels.csv.gz','PDAC original strict labels'));sc=pd.read_csv(source(B/'scoring/signature_validation_20261105/inputs'/row.source_specimen/'cell_scores.csv.gz','PDAC original scores'))
  assert ann.pdo_id.eq(row.group_id).all();ann['author_cell_type']='marker_only:'+ann.lineage_evidence.astype(str);ann['unit_id']=uid;ann['donor_id']=row.donor_id
  lab=lab[(lab.tail_fraction==.25)&lab.signature_id.isin(SIGS)];assert not lab.duplicated(['cell_id','signature_id','method']).any()
  frames=[]
  for sid in SIGS:
   x=pd.DataFrame({'cell_id':cells,'signature_id':sid})
   for method in METHODS:
    a=lab[(lab.signature_id==sid)&(lab.method==method)].set_index('cell_id');assert set(a.index)==set(cells);a=a.loc[cells]
    original=sc[sc.signature_id==sid].set_index('cell_id').loc[cells]
    assert np.allclose(a.continuous_score.to_numpy(),original[method].to_numpy(),atol=1e-12,rtol=0,equal_nan=True)
    x[method]=a.continuous_score.to_numpy();x[method+'_label']=a.predicted_label.to_numpy()
   frames.append(x)
  score=pd.concat(frames,ignore_index=True)
 else:
  ann=pd.read_csv(source(folder/'cell_technical.csv.gz','fixed technical and author annotation'));score=pd.read_csv(source(folder/'scores_labels.csv.gz','unchanged old scores and labels'));score=score[score.signature_id.isin(SIGS)]
 assert not ann.cell_id.duplicated().any() and set(ann.cell_id)==set(cells);ann=ann.set_index('cell_id').loc[cells].reset_index()
 assert ann.unit_id.eq(uid).all() and ann.donor_id.eq(row.donor_id).all()
 data=pg.merge(ann[['cell_id','unit_id','donor_id','n_counts','n_genes','author_cell_type']],on='cell_id',validate='one_to_one',how='left');assert len(data)==len(cells)
 assert np.isfinite(data.n_counts).all() and (data.n_counts>0).all();data['D']=np.log1p(data.n_counts)
 for sid in SIGS:
  a=score[score.signature_id==sid];assert not a.cell_id.duplicated().any() and set(a.cell_id)==set(cells);a=a.set_index('cell_id').loc[cells]
  for m in METHODS:
   data[sid+'__'+m+'__score']=a[m].to_numpy();data[sid+'__'+m+'__label']=a[m+'_label'].to_numpy()
 data.to_csv(dest/'cells.csv.gz',index=False,compression='gzip');units.loc[ix,'input_file']='inputs/'+uid+'/cells.csv.gz'
 checks.append({'unit_id':uid,'n_cells':len(data),'cell_keys_unique':True,'missing_join_cells':0,'source_order_preserved':data.cell_id.tolist()==cells,'donor_map_checked':True,'input_sha256':sha(dest/'cells.csv.gz')})
 print('PREPARED',uid,len(data),flush=True)
units.to_csv(R/'metadata/units.csv',index=False);pd.DataFrame(sources.values()).to_csv(R/'输入与来源清单.csv',index=False,encoding='utf-8-sig');save(R/'checks/input_join_checks.json',checks)
rules={'created_utc':now(),'stage':'before any new adjusted outcome fits','selection':'post first-round directed exploration; original 0/24 and old q unchanged','signatures':SIGS,'methods':METHODS,'programs':PROGRAMS,'versions':VERSIONS,'cohorts':'all four main strata; GBM173 author malignant subset common version only','models':{'M0':'Y~G','M1':'Y~G+ns(D,df=3)','M2':'Y~G+ns(D,df=3)+ns(C,df=3); noncycle only'},'paired_baselines':'M0 on each support; additionally M1 on common-version M2 cells to isolate adding cycle without a cell-set change; descriptive, no extra test family','support':{'quantiles':[.05,.95],'quantile_type_R':7,'inclusive_intersection':True,'min_complete_cells_each_original_tail':100,'original_gate':'prior finite>=400, distinct>=4, both original tails>=100; do not relabel','joint_diagnostic':'pooled quintile grid of trimmed covariates; occupied bins must contain >=100 cells of each group in bins where both groups occur, and >=50% of each retained group must lie in those mixed bins; conservative local comparability screen, not a universal biological threshold; no rebinning search','rank':'full qr rank at R default tol1e-7','scaled_design_kappa_max':1e8,'G_residual_variance_fraction_min':.05,'G_overlap_interpretation':'below .05 indicates covariate basis predicts >95% of group variance; HOLD for near separation, not a drug effect','min_unique_covariate_values':4,'degenerate_outcome_variance':1e-12,'failed_support':'save diagnostics and planned rows; no usable coefficient or inference'},'statistics':{'main_studies':['Krieger2021_PDAC','GSE173278'],'min_donors':6,'bootstrap':20000,'seed':20261110,'seed_derivation':'seed+first8 hex SHA256 of ordered comparison key','sign_flip':'exact two-sided mean; assumes donor effect sign exchangeability/symmetry under null; no cell P','pairing':'same units within each donor then equal-weight donors; paired resampling for changes; no tests for M0 or paired contrasts','LOO':'donor summary means only for two main studies; retain below6 as sensitivity, not inference'},'families':{'M2_UCell':36,'M2_Beyondcell':36,'M1_technical':96,'M2_no_input':72,'GBM173_malignant':42},'candidate':'main M2 UCell both main studies n>=6, same sign, donor CI excludes0, own36-slot q<=.05, leave-one no flip; all required BCS/no-input/GBM malignant sensitivities available >=6 and compatible signs; opposite significant sensitivity is contrary evidence, uncertain opposite or missing is HOLD. small-study opposite directions limit scope. Original24 unchanged.','resources':{'workers':1,'native_threads':1,'wall_budget_hours':10,'disk_budget_GiB':4,'target_peak_memory_GiB':2,'checkpoint':'per-unit support RDS and per-unit fit receipt; only resume matching input/protocol hashes; no old-script imports'},'stop':'complete bounded comparisons, three main figures and <=2 observations; no new cohorts/DE/GSEA/training/production/Feishu/other chats'}
save(R/'design_before_support.json',rules);log('inputs_prepared',n_units=len(units),n_with_input=len(checks),new_outcome_models_run=False)
print('INPUTS_COMPLETE',len(units),len(checks),len(sources),flush=True)
