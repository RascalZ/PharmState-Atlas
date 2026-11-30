"""Read-only synthesis of existing PDAC outputs. No model, test, scoring or enrichment calls."""
from pathlib import Path
import sys,json,hashlib,datetime,itertools
R=Path(__file__).resolve().parent;P=R.parents[2];OLD=R.parent/'pdac_predicted_sr_20261105';DEP=P/'PharmState-Research/expression/GSE217956'
sys.path[:0]=[str(DEP/'.validation_deps'),str(DEP/'.scipy_compat')]
import numpy as np,pandas as pd
(R/'tables').mkdir(exist_ok=True);(R/'figure_data').mkdir(exist_ok=True)
T=R/'tables';F=R/'figure_data';sources={}
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
oldmanifest={a['path']:a['sha256'] for a in json.loads((OLD/'delivery_manifest.json').read_text(encoding='utf-8'))['files']}
sources['old_delivery_manifest']={'path':str(OLD/'delivery_manifest.json'),'sha256':sha(OLD/'delivery_manifest.json'),'verification':'baseline hash of old delivery index'}
def source(rel,key=None):
 p=OLD/rel;actual=sha(p);assert actual==oldmanifest[rel],('old_input_hash_mismatch',rel)
 key=key or rel;sources[key]={'path':str(p),'sha256':actual,'row_keys':'documented in output columns','verification':'machine file/hash check; human manuscript verification pending'};return p
def read(rel,key=None,**kwargs):return pd.read_csv(source(rel,key),**kwargs)
for rel in ['protocol.json','acceptance.json','探索报告.md','Results草稿.md'] :source(rel)
for rel in ['README.md','current_repair_release.json','cohort/eligibility_errata_20261104.json','supervision/POLICY.md','supervision/registry.json','progress/feishu_results_sync_20261106/r4_execution_handoff.md','scoring/signature_validation_20261105/decision.json']:
 p=P/'PharmState-Research'/rel;sources['project:'+rel]={'path':str(p),'sha256':sha(p),'verification':'read-only scope/provenance'}
start={'scope':'Existing PDAC result evidence synthesis only; no refitting, new testing, scoring, enrichment, threshold search or GBM.','started_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'old_candidate_rule':'Main pooled BH<0.05 and abs(logFC)>=0.5; retain original stronger candidate flag outside all11 signature genes and BCS25/U20/U30 direction.','posthoc_synthesis_rules':{'comparison_status':'Compare signs of existing effects, retain original P/FDR separately; same direction is not significance, efficacy or independent replication. Zero effect is no_direction; missing/filtered/insufficient pairs are no_evidence.','remaining_intersection':'Original stronger flag AND all3 existing single-covariate directions AND stored LOO mean aligned with main logFC; then require all available alternative-source comparisons (at least one source) to agree; then all testable within-state comparisons to agree; separately count actual count support in both groups of all12 PDOs. These are descriptive intersections, not new inferential acceptance thresholds. Missing sources never pass.','core_selection':'Proportionality of claim to complete six-drug evidence, patient consistency and method/source/state dependence; no ranking by minimal P or maximal candidate count; no gene-level causal claim.'},'supervision':'Branch not in registry; local actual record only; no self-enrollment, Feishu editing or cross-thread messages.'}
(R/'synthesis_rules.json').write_text(json.dumps(start,ensure_ascii=False,indent=2),encoding='utf-8')
status=read('summaries/DE_status.csv','DE_status');st=read('summaries/stability_summary.csv','stability');conc=read('summaries/contrast_vs_main_concordance.csv','gene_effect_concordance');ps=read('summaries/patient_effect_statistics.csv','patient_statistics');pp=read('summaries/patient_paired_effects.csv','patient_values');ov=read('summaries/signature_state_input_overlap.csv','signature_state_overlap');pair=read('summaries/signature_pair_input_overlap.csv','signature_pair_overlap');paths=read('summaries/all_pathways.csv.gz','all_pathways');mainpaths=read('summaries/main_pathways.csv','main_pathways');read('summaries/pathway_all_reference_comparisons.csv.gz','pathway_references');read('summaries/pathway_input_overlap_sensitivity.csv','pathway_input_sensitivity');oldcand=read('summaries/all_main_candidates_with_robustness.csv.gz','old_candidates');groupst=read('grouping_stability.csv','PDO_group_stability')
drugs=sorted(status.drug.unique());assert len(drugs)==6
def signstatus(values,reference):
 a=np.asarray(values,float);b=np.asarray(reference,float)
 return np.where(~np.isfinite(a)|~np.isfinite(b),'NO_EVIDENCE',np.where((a==0)|(b==0),'NO_DIRECTION',np.where(np.sign(a)==np.sign(b),'DIRECTION_SUPPORTED','INCONSISTENT_DIRECTION')))
def aggregate(checks):
 n=len(checks);yes=sum(x=='DIRECTION_SUPPORTED' for x in checks);no=sum(x=='INCONSISTENT_DIRECTION' for x in checks);gap=n-yes-no
 state='NO_EVIDENCE' if not n or (gap==n) else ('INCONSISTENT' if no else ('PARTIAL_SUPPORT_WITH_GAPS' if gap else 'DIRECTION_SUPPORTED'))
 return state,n,yes,no,gap
def family_group(fam):
 if fam=='primary_U25':return 'main'
 if fam.startswith('alternative_source'):return 'source'
 if fam.startswith('technical_'):return fam
 if fam.startswith('within_state'):return 'within_state'
 if fam=='primary_source_bcs_q25':return 'method_B25'
 if fam in ['primary_source_bcs_q20','primary_source_bcs_q30']:return 'threshold_B20_B30'
 if fam in ['primary_source_ucell_signed_q20','primary_source_ucell_signed_q30']:return 'threshold_U20_U30'
 return 'consensus'
candidate_tables=[];checks_tables=[];scope_tables=[];gene_path_links=[];overview=[]
for drug in drugs:
 print('SYNTHESIZE',drug,flush=True)
 a=status[(status.drug==drug)&(status.family=='primary_U25')].iloc[0]
 full=read(f'summaries/{drug}.all_gene_robustness.csv.gz','gene:'+drug)
 assert full.gene.is_unique
 scope=full[['gene','drug','logFC','pooled_family_FDR','main_candidate','outside_all11_stable_candidate']].copy();scope['disposition']=np.where(scope.main_candidate,'ORIGINAL_MAIN_CANDIDATE','NOT_ORIGINAL_CANDIDATE_NO_NEW_SELECTION');scope_tables.append(scope)
 z=full[full.main_candidate].copy();assert set(z.gene)==set(oldcand.loc[oldcand.drug.eq(drug),'gene'])
 keep=['gene','drug','logFC','pooled_family_FDR','FDR','paired_mean_logCPM_difference','paired_t_CI95_low','paired_t_CI95_high','n_PDO','n_PDO_positive','n_PDO_detected_either_group','n_PDO_detected_both_groups','leave_one_PDO_mean_min','leave_one_PDO_mean_max','own_drug_signature_input','any11_drug_signature_input','state_program_input','lineage_marker_input','outside_all11_stable_candidate','LOO_mean_direction_stable','all3_adjustment_directions_retained']
 c=z[keep].copy();c['candidate_id']=c.drug+'|'+c.gene;c['main_evidence']='gene:'+drug+'#gene='+c.gene
 effects=read('DE/'+a.analysis_id+'.paired_effects.csv.gz','paired_genes:'+drug).set_index('gene').loc[c.gene]
 delta=effects.to_numpy();main_sign=np.sign(c.logFC.to_numpy());c['n_PDO_negative']=(delta<0).sum(axis=1);c['n_PDO_zero_effect']=(delta==0).sum(axis=1);c['n_PDO_direction_matches_main']=((np.sign(delta)==main_sign[:,None])&(delta!=0)).sum(axis=1)
 assert np.array_equal(c.n_PDO_positive.to_numpy(),(delta>0).sum(axis=1))
 c['paired_CI_direction_matches_main']=np.where(main_sign>0,c.paired_t_CI95_low>0,c.paired_t_CI95_high<0)
 c['LOO_mean_direction_matches_main']=np.where(main_sign>0,c.leave_one_PDO_mean_min>0,c.leave_one_PDO_mean_max<0)
 ref=status[status.drug.eq(drug)&~status.analysis_id.eq(a.analysis_id)]
 checklists={};source_defs=ref[ref.family.str.startswith('alternative_source')];state_defs=ref[ref.family.str.startswith('within_state')]
 for b in ref.itertuples():
  col=b.family+'__'+b.signature_id+'__logFC';values=z[col].to_numpy() if col in z else np.full(len(z),np.nan)
  cs=signstatus(values,z.logFC)
  reason=np.where(np.isfinite(values),'existing_effect_sign_only','gene_filtered_or_not_in_existing_comparison')
  if b.status!='TESTED_EXPLORATORY':cs[:]='NO_EVIDENCE';reason[:]='contrast_not_tested_insufficient_PDO_pairs'
  bucket=family_group(b.family);checklists.setdefault(bucket,[]).append((cs,b.status=='TESTED_EXPLORATORY'))
  check=pd.DataFrame({'candidate_id':c.candidate_id.to_numpy(),'drug':drug,'gene':c.gene.to_numpy(),'comparison_id':b.analysis_id,'comparison_family':b.family,'evidence_dimension':bucket,'signature_id':b.signature_id,'source_study':b.study,'method':b.method,'tail_fraction':b.tail_fraction,'stratum':b.stratum,'contrast_status':b.status,'n_complete_PDO_pairs':b.n_complete_PDO_pairs,'main_logFC':c.logFC.to_numpy(),'reference_logFC':values,'direction_status':cs,'reason':reason,'source_id':'gene:'+drug,'source_column':col,'source_row_gene':c.gene.to_numpy(),'status_evidence':'DE_status#analysis_id='+b.analysis_id})
  if b.status=='TESTED_EXPLORATORY':
   extra=['gene','logFC','pooled_family_FDR','paired_mean_logCPM_difference','paired_t_CI95_low','paired_t_CI95_high','n_PDO_detected_either_group','n_PDO_detected_both_groups','n_PDO_positive','leave_one_PDO_mean_min','leave_one_PDO_mean_max']
   refgene=read('DE_FDR/'+b.analysis_id+'.csv.gz','ref:'+b.analysis_id,usecols=extra).set_index('gene').reindex(c.gene).reset_index(drop=True)
   assert np.allclose(refgene.logFC.to_numpy(),values,equal_nan=True,atol=1e-12,rtol=1e-12)
   for field in extra[2:]:check['reference_'+field]=refgene[field].to_numpy()
   check['reference_gene_evidence']='ref:'+b.analysis_id+'#gene='+check.gene
  checks_tables.append(check)
 for bucket in ['method_B25','threshold_U20_U30','threshold_B20_B30','source','technical_mean_log_UMI','technical_mean_n_genes','technical_mean_cycle_program','within_state','consensus']:
  entries=checklists.get(bucket,[]);vals=np.column_stack([x[0] for x in entries]) if entries else np.empty((len(c),0),object)
  agg=[aggregate(row) for row in vals]
  if not entries:agg=[('NO_AVAILABLE_SOURCE' if bucket=='source' else 'NO_EVIDENCE',0,0,0,0)]*len(c)
  for j,label in enumerate(['status','n_expected','n_supported','n_inconsistent','n_no_evidence']):c[bucket+'_'+label]=[row[j] for row in agg]
  if bucket=='within_state':
   available=[x[0] for x in entries if x[1]];av=np.column_stack(available) if available else np.empty((len(c),0),object);c['within_state_available_status']=[aggregate(row)[0] for row in av];c['within_state_contrasts_tested']=len(available);c['within_state_contrasts_expected']=4
 c['intersection_original_stronger']=c.outside_all11_stable_candidate
 c['intersection_plus_adjustments_LOO']=c.intersection_original_stronger&c.LOO_mean_direction_matches_main
 for name in ['technical_mean_log_UMI','technical_mean_n_genes','technical_mean_cycle_program']:c['intersection_plus_adjustments_LOO']&=c[name+'_status'].eq('DIRECTION_SUPPORTED')
 c['intersection_plus_sources']=c.intersection_plus_adjustments_LOO&c.source_status.eq('DIRECTION_SUPPORTED')&c.source_n_expected.gt(0)
 c['intersection_plus_available_states']=c.intersection_plus_sources&c.within_state_available_status.eq('DIRECTION_SUPPORTED')
 c['intersection_plus_all12_count_support']=c.intersection_plus_available_states&c.n_PDO_detected_both_groups.eq(12)
 c['independent_response_evidence']='NOT_ESTABLISHED_PRIOR_VALIDATION_UNCHANGED';c['full_four_state_evidence']='INCOMPLETE_DO_NOT_CALL_ALL_STATES_ROBUST'
 reasons=[]
 for row in c.itertuples():
  rr=[]
  if row.any11_drug_signature_input:rr.append('includes_scoring_input')
  if not row.outside_all11_stable_candidate:rr.append('outside_original_stronger_set')
  if row.source_status=='NO_AVAILABLE_SOURCE':rr.append('no_alternative_source')
  elif row.source_status!='DIRECTION_SUPPORTED':rr.append('alternative_source_disagreement_or_missing_gene')
  if not row.all3_adjustment_directions_retained:rr.append('adjustment_direction_not_retained')
  if row.within_state_available_status!='DIRECTION_SUPPORTED':rr.append('available_state_disagreement_or_missing_gene')
  rr.append('some_states_not_testable')
  if not row.LOO_mean_direction_matches_main:rr.append('LOO_mean_not_aligned_with_main')
  if row.n_PDO_detected_both_groups<12:rr.append('counts_not_present_in_both_groups_all12')
  rr.append('no_independent_efficacy_evidence')
  reasons.append(';'.join(rr))
 c['retain_or_downgrade_reason']=reasons;c['editorial_disposition']=np.where(c.intersection_plus_all12_count_support,'SUPPLEMENT_REMAINING_DIRECTIONAL_ASSOCIATION','SUPPLEMENT_CONTEXT_DEPENDENT_OR_INCOMPLETE')
 if not len(source_defs):
  for flag in ['intersection_plus_sources','intersection_plus_available_states','intersection_plus_all12_count_support']:c[flag]=pd.array([pd.NA]*len(c),dtype='boolean')
 # Leading-edge membership is context, not a gene-level independent validation.
 for mode in ['full','remove_all11_inputs']:
  mp=mainpaths[mainpaths.drug.eq(drug)&mainpaths['mode'].eq(mode)];lookup={}
  for path in mp.itertuples():
   for gene in str(path.leadingEdge).split(';'):lookup.setdefault(gene,[]).append(path)
  names=[];supported=[]
  for row in c.itertuples():
   matches=lookup.get(row.gene,[]);names.append(';'.join(x.pathway for x in matches));supported.append(';'.join(x.pathway for x in matches if x.pooled_family_FDR<.05 and np.sign(x.NES)==np.sign(row.logFC)))
   for p in matches:gene_path_links.append(dict(candidate_id=row.candidate_id,drug=drug,gene=row.gene,mode=mode,pathway=p.pathway,NES=p.NES,existing_pooled_FDR=p.pooled_family_FDR,leading_edge_n=p.leading_edge_count,leading_edge_own_input_n=p.leading_edge_own_input_count,leading_edge_all11_input_n=p.leading_edge_all11_input_count,main_gene_pathway_direction_same=bool(np.sign(p.NES)==np.sign(row.logFC)),evidence=f'main_pathways#drug={drug};mode={mode};pathway={p.pathway}'))
  c[mode+'_leading_edge_pathways']=names;c[mode+'_significant_same_direction_leading_edge_pathways']=supported
 candidate_tables.append(c)
 mr=st[st.drug.eq(drug)&st.kind.eq('method')&st.primary_signature].iloc[0];cy=ps[ps.drug.eq(drug)&ps.kind.eq('program')&ps.feature.eq('cycle_program')].set_index('method');inp=ov[ov.drug.eq(drug)&ov.primary&ov.program.eq('cycle_program')].iloc[0]
 record={'drug':drug,'n_PDO_model':12,'n_main_genes_tested':len(full),'n_original_main_candidates':len(c),'n_original_stronger':int(c.outside_all11_stable_candidate.sum()),'n_alternative_signatures':source_defs.signature_id.nunique(),'alternative_sources':'/'.join(sorted(source_defs.study.unique())) or 'NO_AVAILABLE_SOURCE','n_tested_states':int(state_defs.status.eq('TESTED_EXPLORATORY').sum()),'n_expected_states':4,'method_rho_median':mr.rho_median,'method_S_Jaccard_median':mr.S_jaccard_median,'method_R_Jaccard_median':mr.R_jaccard_median,'cycle_signature_native_overlap':inp.native_overlap_count,'cycle_signature_positive_arm_overlap':inp.native_up_overlap,'cycle_signature_negative_arm_overlap':inp.native_down_overlap,'cycle_program_native_size':inp.n_native_program_genes,'overview_evidence':f'gene:{drug};patient_statistics#drug={drug},feature=cycle_program;stability#drug={drug};DE_status#drug={drug}'}
 for method in ['ucell_signed','bcs']:
  cr=cy.loc[method]
  for field in ['mean_S_minus_R','bootstrap_CI95_low','bootstrap_CI95_high','n_PDO_positive','n_PDO_negative','BH_family_FDR','LOO_mean_min','LOO_mean_max']:record['cycle_'+method+'_'+field]=cr[field]
 for cov in ['mean_log_UMI','mean_n_genes','mean_cycle_program']:record['gene_effect_rho_adjust_'+cov]=conc.loc[conc.drug.eq(drug)&conc.family.eq('technical_'+cov),'logFC_Spearman'].iloc[0]
 for flag in ['intersection_original_stronger','intersection_plus_adjustments_LOO','intersection_plus_sources','intersection_plus_available_states','intersection_plus_all12_count_support']:record['n_'+flag]=int(c[flag].sum())
 record['n_remaining_all12_same_direction']=int((c.intersection_plus_all12_count_support&c.n_PDO_direction_matches_main.eq(12)).sum());overview.append(record)
 if not len(source_defs):
  for flag in ['n_intersection_plus_sources','n_intersection_plus_available_states','n_intersection_plus_all12_count_support','n_remaining_all12_same_direction']:record[flag]=np.nan
pd.concat(candidate_tables,ignore_index=True).to_csv(T/'candidate_evidence_matrix.csv',index=False)
allchecks=pd.concat(checks_tables,ignore_index=True);allchecks.to_csv(T/'candidate_checks_long.csv.gz',index=False,compression='gzip')
infer=[]
for (candidate,dimension),a in allchecks.groupby(['candidate_id','evidence_dimension'],sort=False):
 ok=a.reference_pooled_family_FDR.notna();same=a.direction_status.eq('DIRECTION_SUPPORTED');ci=np.where(a.main_logFC>0,a.reference_paired_t_CI95_low>0,a.reference_paired_t_CI95_high<0)
 infer.append(dict(candidate_id=candidate,evidence_dimension=dimension,n_checks=len(a),n_reference_results=int(ok.sum()),n_same_direction=int(same.sum()),n_same_direction_existing_FDR05=int((same&(a.reference_pooled_family_FDR<.05)).sum()),n_existing_paired_CI_aligned=int((ok&ci).sum()),minimum_reference_PDO_both_groups_detected=a.reference_n_PDO_detected_both_groups.min(),note='Existing statistics only; direction and FDR/interval support are distinct; no new tests'))
pd.DataFrame(infer).to_csv(T/'candidate_existing_inference_support.csv',index=False)
pd.concat(scope_tables,ignore_index=True).to_csv(T/'all_gene_scope_ledger.csv',index=False)
pd.DataFrame(gene_path_links).to_csv(T/'candidate_leading_edge_links.csv',index=False)
overview=pd.DataFrame(overview);overview.to_csv(T/'six_drug_evidence_overview.csv',index=False)
# Complete pathway-level matrix, including all unavailable contrasts and absent gene-set coverage.
allterms=sorted(mainpaths.pathway.unique());pindex={(x.analysis_id,x.mode,x.pathway):x for x in paths.itertuples()};mindex={(x.drug,x.mode,x.pathway):x for x in mainpaths.itertuples()};prows=[]
for a in status.itertuples():
 for mode in ['full','remove_all11_inputs']:
  for term in allterms:
   m=mindex[(a.drug,mode,term)];p=pindex.get((a.analysis_id,mode,term));why='existing_result' if p is not None else ('contrast_not_tested_insufficient_pairs' if a.status!='TESTED_EXPLORATORY' else 'pathway_not_tested_gene_set_coverage')
   ds=signstatus([p.NES if p else np.nan],[m.NES])[0]
   prows.append(dict(drug=a.drug,mode=mode,pathway=term,analysis_id=a.analysis_id,family=a.family,comparison_group=family_group(a.family),signature_id=a.signature_id,study=a.study,contrast_status=a.status,n_PDO_pairs=a.n_complete_PDO_pairs,main_NES=m.NES,main_FDR=m.pooled_family_FDR,reference_NES=p.NES if p else np.nan,reference_FDR=p.pooled_family_FDR if p else np.nan,direction_status=ds,existing_reference_FDR05=bool(p and p.pooled_family_FDR<.05),leading_edge_n=p.leading_edge_count if p else np.nan,leading_edge_own_input_n=p.leading_edge_own_input_count if p else np.nan,leading_edge_all11_input_n=p.leading_edge_all11_input_count if p else np.nan,matched_size=p.size if p else np.nan,reason=why,evidence=f'all_pathways#analysis_id={a.analysis_id};mode={mode};pathway={term}' if p else f'DE_status#analysis_id={a.analysis_id}'))
   if why=='pathway_not_tested_gene_set_coverage':
    covkey='coverage:'+a.analysis_id+':'+mode
    coverage=read(f'pathways/{a.analysis_id}__{mode}.csv.coverage.csv',covkey).set_index('pathway').loc[term]
    prows[-1]['evidence']=covkey+'#pathway='+term
    prows[-1]['matched_size']=coverage.matched_size
    prows[-1]['reason']+=':'+str(coverage.reason)
pl=pd.DataFrame(prows);pl.to_csv(T/'pathway_checks_long.csv',index=False)
path_summary=[]
for (drug,mode,term),g in pl.groupby(['drug','mode','pathway']):
 m=mindex[(drug,mode,term)];r=dict(drug=drug,mode=mode,pathway=term,NES=m.NES,existing_FDR=m.pooled_family_FDR,leading_edge_n=m.leading_edge_count,leading_edge_own_input_n=m.leading_edge_own_input_count,leading_edge_all11_input_n=m.leading_edge_all11_input_count,evidence=f'main_pathways#drug={drug};mode={mode};pathway={term}')
 for group in ['method_B25','threshold_U20_U30','threshold_B20_B30','source','technical_mean_log_UMI','technical_mean_n_genes','technical_mean_cycle_program','within_state']:
  z=g[g.comparison_group.eq(group)];q=aggregate(z.direction_status.tolist())
  for j,k in enumerate(['status','n_expected','n_supported','n_inconsistent','n_no_evidence']):r[group+'_'+k]=q[j]
  if group=='source' and not len(z):r[group+'_status']='NO_AVAILABLE_SOURCE'
  if group=='within_state':r['within_state_available_status']=aggregate(z.loc[z.contrast_status.eq('TESTED_EXPLORATORY'),'direction_status'].tolist())[0]
 path_summary.append(r)
pd.DataFrame(path_summary).to_csv(T/'pathway_evidence_matrix.csv',index=False)
program=ps.copy();program['evidence']='patient_statistics#drug='+program.drug+';method='+program.method+';kind='+program.kind+';feature='+program.feature
program['existing_result_status']=np.where(program.BH_family_FDR<.05,'MEETS_EXISTING_EXPLORATORY_BH','DOES_NOT_MEET_EXISTING_EXPLORATORY_BH_NOT_EQUIVALENCE');program.to_csv(T/'all_program_composition_evidence.csv',index=False)
st.to_csv(T/'all_grouping_stability_evidence.csv',index=False);conc.to_csv(T/'all_gene_effect_concordance.csv',index=False);status[status.status.ne('TESTED_EXPLORATORY')].to_csv(T/'not_tested_comparisons.csv',index=False)
# Export exact existing figure data. No uncertainty recalculation or statistical fitting.
pp[pp.kind.eq('program')&pp.feature.eq('cycle_program')].to_csv(F/'cycle_PDO_effects.csv',index=False)
ps[ps.kind.eq('program')&ps.feature.eq('cycle_program')].to_csv(F/'cycle_existing_CI.csv',index=False)
ov[ov.primary&ov.program.eq('cycle_program')].to_csv(F/'cycle_input_overlap.csv',index=False)
conc[conc.family.str.startswith('technical_')].to_csv(F/'existing_adjustment_concordance.csv',index=False)
groupst[groupst.kind.eq('source')].to_csv(F/'source_PDO_correlations.csv',index=False)
st[st.kind.eq('source')].to_csv(F/'source_existing_summary.csv',index=False)
pl[pl.family.str.startswith('alternative_source')&pl['mode'].eq('full')&pl.pathway.isin(['HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT'])].to_csv(F/'source_cycle_pathway_effects.csv',index=False)
overview.to_csv(F/'six_drug_intersection_counts.csv',index=False)
show=status[(status.family.isin(['primary_U25','primary_source_bcs_q25']))|status.family.str.startswith('alternative_source')][['analysis_id','study','method','signature_id']]
paths[paths.pathway.isin(['HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT'])].merge(show,on='analysis_id',validate='many_to_one').to_csv(F/'all_sources_cycle_pathway_results.csv',index=False)
(R/'source_manifest.json').write_text(json.dumps({'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'sources':sources},ensure_ascii=False,indent=2),encoding='utf-8')
print(overview[['drug','n_original_main_candidates','n_original_stronger','n_intersection_plus_adjustments_LOO','n_intersection_plus_sources','n_intersection_plus_available_states','n_intersection_plus_all12_count_support','n_remaining_all12_same_direction']].to_string(index=False))
print('READ_ONLY_SYNTHESIS_COMPLETE',flush=True)
