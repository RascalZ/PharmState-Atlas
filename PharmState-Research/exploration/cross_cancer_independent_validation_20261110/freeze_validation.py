from common import *
import shutil
(R/'assets').mkdir(exist_ok=True)
for name in ['drug_signatures.json','proposed_program_gene_sets.json']:
 src=PILOT/'assets'/name;shutil.copy2(src,R/'assets'/('all11_drug_signatures.json' if name=='drug_signatures.json' else name))
sigs=json.loads((R/'assets/all11_drug_signatures.json').read_text());save(R/'assets/drug_signatures.json',[s for s in sigs if s['signature_id'] in SIGS])
cfg={'version':'1.0','frozen_utc':now(),'stage':'before new counts scoring, labels and state associations','question':'Independent donor direction validation of relative predicted groups versus fixed expression programs',
 'cohorts':{'GSE185214':{'cancer':'GBM','selection':'Timepoint=0d; CART=Untreated; Tumor in 8539,8673,8977,9057','excluded_overlap':'8167 is UP-8167 in already-used GSE141946; all of this donor excluded','n_planned_donors':4,'model':'patient-derived suspension GBO, no exogenous EGF/FGF or Matrigel','assay':'Drop-seq, author-filtered UMI counts','composition':'all author-retained baseline cells primary; author Neoplastic subset supporting'},'GSE297148':{'cancer':'PDAC','selection':'GSM8984694 and GSM8984696 model-specific demuxlet h5ad only; HCM-BROD-0110-C25,HCM-CSHL-0073-C25,HCM-CSHL-0078-C25,HCM-CSHL-0089-C25','excluded':'all tumors, CRC, GBM 2D/neurosphere models, metastatic replicates, same-donor additional units','n_planned_donors':4,'model':'author 3D pancreatic organoids, primary source specimens','assay':'10x single-nucleus UMI counts; separate directional comparison due nuclear versus whole-cell assay','composition':'author retained demultiplexed organoid nuclei; malignant-only analysis HOLD if no author approved map'}},
 'selection_rationale':'two clearly mapped new-donor datasets, one per cancer; selected by identity and available counts before associations, not significance. GSE296813 retained as qualified candidate needing more donor/clinical metadata, no counts downloaded or score examined.',
 'independence':'different donor collection from Krieger/Heidelberg and GBM JK; exclude known Penn overlap UP-8167; identifiers and institution/publication checked, no genomic identity assay performed',
 'signatures':SIGS,'methods':['ucell_signed','bcs'],'primary_method':'ucell_signed','reference_direction_cycle':{'sig-21304':-1,'sig-20898':1,'sig-21426':1},
 'primary_endpoints':'three fixed cycle associations M0 and depth-adjusted M1; M1 primary robustness reading; S minus R',
 'secondary_endpoints':'oxaliplatin only: EMT,hypoxia,apoptosis M0,M1,M2(depth+cycle); one grouped secondary observation, all three always reported',
 'versions':['common_raw4','common_raw4_remove_all11'],'input_exclusion':'remove_all11 lists copied exactly from prior user-approved lists, not recreated from only selected signatures',
 'coverage':'exact symbols, retain duplicates as ambiguous background-only; require every fixed program gene to be uniquely present for direct same-program comparison; if missing report HOLD, no zero imputation or silent resizing. Drug arms existing >=200/250 uniquely matched each; per-cell >=50 detected signature genes.',
 'grouping':'existing strict within-unit q25/q75, >=400 finite cells, >=4 distinct scores, each tail>=100; ties excluded; all-cell labels frozen for subset analysis',
 'program':'existing mean log1p(count/total_UMI*10000), exact fixed gene lists; within-model no variance => HOLD',
 'models':'reuse prior R spline estimation unchanged: M0~G; M1~G+ns(log1pUMI,df=3); M2~G+ns(log1pUMI,3)+ns(cycle,3); same-support M0 paired with adjusted effect',
 'support':'each covariate separate S/R 5-95% support intersection; >=100 each tail within joint support; existing quintile mixed-bin diagnostic recorded, not donor count rescue; previous rank, kappa<=1e8, group residual variance>=.05 retained',
 'statistical_unit':'donor, units equally averaged then donors equally averaged; no cell p-values; no pooling studies as exchangeable cancer replicates',
 'inference':'at most4 new donors each: descriptive effects, range, sign counts, leave-one descriptive mean only; no p,q,bootstrap CI or confirmatory success label. No reuse of old donors to increase n.',
 'future_formal_rule':'a future frozen primary 3-test family within each new independent eligible study can be used at >=6 donors; it is not run here. Existing 0/24 and 0/9 HOLD unchanged.',
 'direction_grading':'report all k/n signs including disagreement; same direction in two new studies is directional support only, not formal confirmation; failure of support or identity is unidentifiable/HOLD, not zero biological effect',
 'sensitivities':'second scoring method, removed-input program and available author neoplastic subset provide graded support/discordance; not required all to have n>=6; no changing source/threshold after outcome',
 'budget':{'wall_hours':10,'download_GiB':10,'max_expression_cohorts':2,'threads':1,'model_workers':1,'target_working_RAM_GiB':2},
 'stop':'complete fixed panel or explicit scientific input HOLD; no DE,GSEA,training,drug-specific mechanism,production,Feishu or other-chat messaging'}
assert not (R/'protocol.json').exists(),'do not overwrite frozen plan'
save(R/'protocol.json',cfg)
files=[R/'protocol.json',R/'assets/drug_signatures.json',R/'assets/all11_drug_signatures.json',R/'assets/proposed_program_gene_sets.json']
save(R/'checks/protocol_freeze.json',{'utc':now(),'files':[{'path':str(p.relative_to(R)),'sha256':sha(p)} for p in files],'new_association_results_exist':False})
log('validation_protocol_frozen',main_skill='statistical-analysis',cohorts=list(cfg['cohorts']),status='new_data_directional_validation_only')
print('FROZEN',sha(R/'protocol.json'))
