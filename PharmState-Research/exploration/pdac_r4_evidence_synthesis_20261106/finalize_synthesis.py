"""Audit and describe existing-result synthesis; no new statistical inference."""
from pathlib import Path
import sys,json,hashlib,datetime,csv,re,subprocess
R=Path(__file__).resolve().parent; P=R.parents[2]; OLD=R.parent/'pdac_predicted_sr_20261105'
DEP=P/'PharmState-Research/expression/GSE217956'
sys.path[:0]=[str(DEP/'.validation_deps'),str(DEP/'.scipy_compat')]
import pandas as pd
import numpy as np
T=R/'tables'; F=R/'figure_data'; W=R/'writing_evidence'; W.mkdir(exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''): h.update(b)
 return h.hexdigest()
def save(name,text): (R/name).write_text(text.strip()+'\n',encoding='utf-8')
def jsave(name,obj): (R/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def link(name,path): return '['+name+'](<'+str(Path(path).resolve().as_posix())+'>)'
def tablink(name):return link(name,T/name)
def fmt(x,d=3):return f'{x:.{d}f}'

c=pd.read_csv(T/'candidate_evidence_matrix.csv'); ov=pd.read_csv(T/'six_drug_evidence_overview.csv').set_index('drug')
scope=pd.read_csv(T/'all_gene_scope_ledger.csv'); pl=pd.read_csv(T/'pathway_checks_long.csv'); pm=pd.read_csv(T/'pathway_evidence_matrix.csv')
ps=pd.read_csv(F/'cycle_existing_CI.csv'); sources=json.loads((R/'source_manifest.json').read_text(encoding='utf-8'))['sources']
checks={}
def check(name,condition):
 checks[name]=bool(condition)
 assert condition,name
check('all_six_drugs',c.drug.nunique()==6)
check('candidate_ids_unique',c.candidate_id.is_unique)
check('all_original_main_candidates',len(c)==14521)
check('all_main_gene_scope',len(scope)==98595)
check('original_stronger_count',int(c.outside_all11_stable_candidate.sum())==10505)
check('main_model_12_PDO_each_gene',c.n_PDO.eq(12).all())
check('actual_count_support_not_assumed_all12',c.n_PDO_detected_both_groups.lt(12).any())
missing=c.drug.isin(['5-fu','irinotecan'])
check('no_source_is_unknown_not_pass',c.loc[missing,'source_status'].eq('NO_AVAILABLE_SOURCE').all() and c.loc[missing,'intersection_plus_sources'].isna().all())
flags=['intersection_original_stronger','intersection_plus_adjustments_LOO','intersection_plus_sources','intersection_plus_available_states','intersection_plus_all12_count_support']
for prev,nxt in zip(flags,flags[1:]):
 check('nested_'+nxt,not ((c[nxt].fillna(False).astype(bool)) & ~c[prev].fillna(False).astype(bool)).any())
check('all_state_evidence_marked_incomplete',c.full_four_state_evidence.eq('INCOMPLETE_DO_NOT_CALL_ALL_STATES_ROBUST').all())
check('pathway_matrix_complete',len(pm)==600 and len(pl)==9400)
check('pathway_actual_results',pl.reference_NES.notna().sum()==8199)
check('pathway_insufficient_pair_gaps',pl.reason.eq('contrast_not_tested_insufficient_pairs').sum()==1200)
check('one_pathway_coverage_gap',pl.reason.str.startswith('pathway_not_tested_gene_set_coverage').sum()==1)
check('removed_input_pathways_no_direct_input_leading_edge',pl.loc[pl['mode'].eq('remove_all11_inputs')&pl.reference_NES.notna(),'leading_edge_all11_input_n'].eq(0).all())
original_ps=pd.read_csv(OLD/'summaries/patient_effect_statistics.csv')
pd.testing.assert_frame_equal(ps.reset_index(drop=True),original_ps[original_ps.kind.eq('program')&original_ps.feature.eq('cycle_program')].reset_index(drop=True))
check('figure_mean_CI_exact_existing_rows',True)
pdo=pd.read_csv(F/'cycle_PDO_effects.csv')
check('figure_PDO_denominators',len(pdo)==144 and pdo.groupby(['drug','method']).size().eq(12).all())
srcpdo=pd.read_csv(F/'source_PDO_correlations.csv')
check('source_PDO_denominators',len(srcpdo)==120 and srcpdo.groupby(['drug','signature_id','comparison']).size().eq(12).all())
for key,s in sources.items(): check('source_hash:'+key,sha(s['path'])==s['sha256'])
long=pd.read_csv(T/'candidate_checks_long.csv.gz')
check('candidate_check_keys_unique',not long.duplicated(['candidate_id','comparison_id']).any())
check('candidate_check_coverage',set(long.candidate_id)==set(c.candidate_id))
check('missing_reference_not_supported',long.loc[long.reference_logFC.isna(),'direction_status'].eq('NO_EVIDENCE').all())
check('existing_direction_and_inference_separate','reference_pooled_family_FDR' in long and 'reference_paired_t_CI95_low' in long)
check('paired_effect_denominators',((c.n_PDO_positive+c.n_PDO_negative+c.n_PDO_zero_effect)==12).all())
check('no_source_pathway_unknown',pm.loc[pm.drug.isin(['5-fu','irinotecan']),'source_status'].eq('NO_AVAILABLE_SOURCE').all())
check('source_intersection_missing_summary_not_zero',ov.loc[['5-fu','irinotecan'],'n_intersection_plus_all12_count_support'].isna().all())
oldc=pd.read_csv(OLD/'summaries/all_main_candidates_with_robustness.csv.gz').set_index(['drug','gene'])
cz=c.set_index(['drug','gene'])
for field in ['logFC','pooled_family_FDR','n_PDO_detected_both_groups']:
 check('original_candidate_values:'+field,np.allclose(cz[field],oldc.reindex(cz.index)[field],equal_nan=True))
remain=c[c.intersection_plus_all12_count_support.fillna(False).astype(bool)]
check('remaining_intersection_count',len(remain)==2662)
visual=json.loads((R/'visual_review.json').read_text(encoding='utf-8'))
for item in visual['images']:
 check('visual_review_bound_to_current_png:'+item['path'],sha(R/item['path'])==item['sha256'])
inf=pd.read_csv(T/'candidate_existing_inference_support.csv')
check('inference_support_dimensions_unique',not inf.duplicated(['candidate_id','evidence_dimension']).any())
counts={'original_main_candidates':len(c),'original_stronger_candidates':int(c.outside_all11_stable_candidate.sum()),'all_main_genes':len(scope),'candidate_comparison_rows':len(long),'candidate_inference_summary_rows':len(inf),'main_pathway_rows':len(pm),'pathway_comparison_rows':len(pl),'existing_pathway_results':int(pl.reference_NES.notna().sum()),'remaining_four_drug_directional_candidates':len(remain),'source_files_hash_checked':len(sources)}
del long

zh={'5-fu':'5-FU','erlotinib':'厄洛替尼','gemcitabine':'吉西他滨','irinotecan':'伊立替康','oxaliplatin':'奥沙利铂','paclitaxel':'紫杉醇'}
reasons={
'5-fu':('保留为方法/技术依赖例子；基因放补充','周期差异：UCell 7/12 PDO为正，Beyondcell 12/12为正；UCell G2M富集为负且未达既有BH门槛，Beyondcell为正','无替代来源；UMI/检测基因数调整后的基因效应rho约0.22/0.23；不能称通用周期关联或跨来源稳健'),
'erlotinib':('保留主干周期负向关联；候选基因放补充','两方法均12/12 PDO为负；CTRP/PRISM的E2F/G2M均负向，移除输入后仍保留','周期程序与签名重叠78基因，77在负向臂；周期调整后基因效应rho 0.107；仅1/4状态可检验'),
'gemcitabine':('保留主干周期正向关联及多来源对照；候选基因放补充','两方法均12/12 PDO为正；CTRP/GDSC/PRISM的E2F/G2M均正向，移除输入后仍保留','周期调整后基因效应rho 0.202；来源评分rho约0.21–0.35；3/4状态可检验，不等于所有细胞标签稳定'),
'irinotecan':('保留主干周期正向关联；来源结论保留未知','两方法均12/12 PDO为正；两个周期通路移除输入后仍正向','无替代来源；25个周期基因在签名正向臂；周期调整后基因效应rho 0.167；仅1/4状态可检验'),
'oxaliplatin':('保留主干周期正向关联及来源对照；候选基因放补充','两方法均12/12 PDO为正；CTRP/PRISM周期通路保持正向；来源评分rho约0.51','周期调整后基因效应rho 0.331；仅1/4状态可检验；方向候选仍缺独立反应证据'),
'paclitaxel':('保留主干“证据层级不同”例子；不作为稳定细胞分组或机制','来源评分rho：UCell 0.0165，Beyondcell −0.1297；但两来源两方法E2F/G2M均正向，移除输入后仍达既有BH门槛','周期均值：UCell为正，Beyondcell区间跨0；全基因来源效应rho约−0.10/−0.09；仍有133个方向交集候选，不能一并否定')}
decisionrows=[]
for d,r in ov.iterrows():
 a,b,e=reasons[d];decisionrows.append({'drug':d,'drug_zh':zh[d],'placement':a,'support':b,'limits':e,'remaining_count':r.n_intersection_plus_all12_count_support,'source_status':'NO_AVAILABLE_SOURCE' if r.n_alternative_signatures==0 else 'AVAILABLE_CHECKS_NOT_INDEPENDENT_VALIDATION','evidence':r.overview_evidence+';all_pathways;gene_effect_concordance','independent_validation':'Matched independent PDO drug-response and orthogonal state measurements not established'})
pd.DataFrame(decisionrows).to_csv(T/'six_drug_retention_decisions.csv',index=False,encoding='utf-8-sig')

summaryrows=[]
for d,r in ov.iterrows():
 u=ps[(ps.drug==d)&(ps.method=='ucell_signed')].iloc[0];b=ps[(ps.drug==d)&(ps.method=='bcs')].iloc[0]
 direction=lambda x:f"{int(x.n_PDO_positive)}正/{int(x.n_PDO_negative)}负"
 summaryrows.append(f'|{zh[d]}|{u.mean_S_minus_R:+.3f} [{u.bootstrap_CI95_low:+.3f}, {u.bootstrap_CI95_high:+.3f}]；{direction(u)}|{b.mean_S_minus_R:+.3f} [{b.bootstrap_CI95_low:+.3f}, {b.bootstrap_CI95_high:+.3f}]；{direction(b)}|{r.alternative_sources}|{int(r.n_tested_states)}/4|')
intersection=[]
for d,r in ov.iterrows():
 vals=[r.n_original_main_candidates,r.n_original_stronger,r.n_intersection_plus_adjustments_LOO,r.n_intersection_plus_sources,r.n_intersection_plus_available_states,r.n_intersection_plus_all12_count_support,r.n_remaining_all12_same_direction]
 intersection.append('|'+zh[d]+'|'+'|'.join('未知' if pd.isna(x) else str(int(x)) for x in vals)+'|')

save('R4证据收束说明.md',f'''
# R4 证据收束：已有 PDAC 结果

建议主干保留两条：**预测分组与周期状态的关联；签名来源稳定性随证据层级而变。** 不将单个基因升级为药物耐受机制。本轮为结果后的描述性整理，未新增评分、模型、检验或通路富集，也未启动 GBM。

## 一、共有状态关联：先看 PDO 层面的效应

两方法在吉西他滨、伊立替康、奥沙利铂中均呈12/12 PDO正向周期差异，在厄洛替尼中均呈12/12负向差异。这是现有证据最完整的生物状态结果。它描述表达分组与增殖相关程序的联系，不能替代药效。周期程序可能有生物学意义，也可能被签名定义部分带入，不能一律当作应剔除的噪声。

下表为预测S−R的周期表达程序均值及既有95% PDO bootstrap区间；每方法每药12个PDO。数值单位为既有基因集平均log1p(CP10k)的差，不是药物敏感率。末列为可实施的四个周期×EMT同状态比较数。

|药物|UCell：均值 [95%CI]；PDO方向|Beyondcell：均值 [95%CI]；PDO方向|替代来源|可检验状态|
|---|---|---|---|---|
{chr(10).join(summaryrows)}

证据：{tablink('all_program_composition_evidence.csv')}；{link('图1',R/'figures/R4_Figure1_state_associations.pdf')}。

不一致也保留：5-FU的UCell仅7/12为正（既有BH=0.0558），Beyondcell则12/12为正；不能因为bootstrap区间未跨0就忽略原检验结果。紫杉醇UCell均值为正，但Beyondcell区间跨0（BH=0.704）。这些是方法依赖/不确定，均不等于“没有生物效应”。不以一药显著、另一药不显著判断药物特异性。

直接输入重叠在厄洛替尼尤其明显：312个实际匹配的周期基因中，78个属于该药签名，77个在负向臂；伊立替康的25个重叠基因全在正向臂。单独加周期协变量后，厄洛替尼、吉西他滨、伊立替康、奥沙利铂的基因效应排序与主模型rho分别为0.107、0.202、0.167、0.331。它们表示整个差异模式会随调整变化，不是“周期解释了多少方差”，也不证明因果去混杂。5-FU对UMI及检测基因数单独调整更敏感（rho 0.223/0.226）。所有调整均完整保留于 {tablink('all_gene_effect_concordance.csv')}。

## 二、来源依赖：细胞标签、基因模式和通路必须分别评价

紫杉醇更换CTRP为PRISM后，PDO内评分rho中位数为UCell 0.0165、Beyondcell −0.1297；来源分组对应的全基因logFC与主模型rho为−0.0999/−0.0901。因此，不能把这个药的预测细胞标签当成稳定分类。

但E2F/G2M在紫杉醇两来源、两方法中均保持正向富集；从排序基因集合移除全部11条签名输入后仍符合原探索性BH<0.05（其中CTRP/Beyondcell/E2F为0.0441）。厄洛替尼两来源保持负向，吉西他滨三来源及奥沙利铂两来源保持正向。**这说明通路层面的共同关联可以与细胞分组不一致同时存在；不能从低评分相关直接推导“所有基因和通路都失效”。** 反之，通路保留也不能证明每个候选基因保留或标签有效。

5-FU没有替代来源，且UCell的G2M为负向、未达到既有BH门槛，Beyondcell为正向；伊立替康也没有替代来源。两药的跨来源状态均为未知。两方法使用同一签名、多个来源作用于同一批PDO，均不是独立样本复现。

证据：{link('图2',R/'figures/R4_Figure2_source_dependence.pdf')}；{link('全部来源E2F/G2M数值',F/'all_sources_cycle_pathway_results.csv')}；{tablink('pathway_evidence_matrix.csv')}。图中周期通路的选择用于解释上述状态结果，属于结果后的展示；完整50条Hallmark未隐藏。

## 三、剩余候选：保留完整清单，暂放补充

下面每列明确取上一列的交集，计数不相互偷换。A=原主候选（既有六药合并BH<0.05且abs(logFC)≥0.5）；B=原较强候选（全部11签名输入外且BCS25/U20/U30方向保留）；C=B再要求三项单协变量方向及既有留一PDO均值方向与主logFC一致；D=C再要求所有可用替代来源/两方法方向一致，且必须有替代来源；E=D再要求所有已实施同状态比较方向一致；F=E再要求该基因在全部12PDO两组均有原始计数；G=F中全部12PDO配对效应也与主logFC同向。C至G是本轮结果后的描述性交集，不是预先冻结的科学门槛。

|药物|A|B|C|D|E|F|G|
|---|---:|---:|---:|---:|---:|---:|---:|
{chr(10).join(intersection)}

四个有替代来源的药物合计F=2662个“药物×基因”条目，不能称2662个独立基因或已验证标志物。F要求全部PDO两组有计数，不要求全部PDO同向；后者单独列G。无替代来源的两药保留C=149/1800个条目，D以后为未知，不能写成0或通过。

这些交集只要求方向；**不保证所有参考比较的既有FDR均<0.05或既有区间均排除0**。BCS20/30和共识分组等已列入完整矩阵，但未加进该交集，不得将F称为“所有检查通过”。12/24同状态比较因配对不足未实施，所有药均缺cycle-high/EMT-high证据。基因有无表达、比较能否实施及通路覆盖不足分别记缺口。通路的9400个预期记录包含8199个既有结果、1200个未检验记录，以及1个移除输入后基因集覆盖不足记录。

候选和逐项依据：{tablink('candidate_evidence_matrix.csv')}、{tablink('candidate_checks_long.csv.gz')}、{tablink('candidate_existing_inference_support.csv')}。主基因效应来自edgeR；表中另列的配对logCPM均值及t区间不是edgeR系数区间，留一PDO记录也不是重拟合edgeR。{tablink('candidate_leading_edge_links.csv')}单独记录通路贡献基因及输入重叠，不作为独立验证。

## 主干与补充的安排

主干用图1展示周期关联及输入/调整边界，用图2展示来源依赖与通路保留并存。选择依据是完整六药的可解释模式和患者层面的方向，不是最小P值或最多差异基因。基因候选、其他程序/组成结果、阈值/共识比较、全部Hallmark和不足配对项放补充；逐药理由见 {tablink('six_drug_retention_decisions.csv')}。不强选“最漂亮”的基因作机制。

当前最多可称“相对预测表达分组的探索性状态关联及来源敏感性”。表达定义分组后再比较表达仍有选择性；移除输入只能减轻直接重叠，不能消除循环性。原实测反应验证的UCell六药均值rho为0.0793（95%CI −0.2595至0.3832；置换P=0.25412），原冻结门槛未通过，本次不改判。

若后续要升级为药物反应结论，需在独立PDO/独立批次中获得与处理前表达匹配的真实药效，并用独立于评分的周期/增殖测量核查状态关联；机制因果还需相应功能证据。跨研究表达复现本身不能替代这些证据。本轮在此停止。

## 方法与记录

这是已有分析的证据整理和待人工审阅草稿，未改release。机器核对见 {link('audit.json',R/'audit.json')}；数值核对不等于科学验证。技能实际使用记录见 {link('activity_record.json',R/'activity_record.json')}。Scientific Agent Skills用于证据审查、写作与图表工作流，已列入软件引用：Kassis T, Agarwal V, He Y, Patel D, Brueckner AM. Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents (2026). [DOI](https://doi.org/10.48550/arXiv.2609.00065)。该引用不提供本项目生物学结论的证据。
''')

boundaries=[
 {'claim_id':'C001','core_association':'预测分组与周期状态','observed':'四药在两方法的PDO周期差异方向一致；厄洛替尼负向，其余三药正向','support':'12PDO配对均值、既有bootstrapCI、逐PDO方向；图1A','counter_or_missing':'5-FU和紫杉醇有方法依赖；输入直接重叠；周期调整改变基因模式；同状态证据不全','maximum_claim':'表达定义的相对预测组存在周期状态关联','cannot_claim':'真实敏感/耐药；药物特异机制；经因果去混杂；全部六药一致','independent_evidence_needed':'独立PDO/批次的真实反应及评分以外的周期/增殖测量','placement':'主干图1；候选细节补充'},
 {'claim_id':'C002','core_association':'来源稳定性随证据层级而异','observed':'紫杉醇来源评分及全基因模式一致性低，E2F/G2M富集方向仍保留；其他可用来源及两项缺来源药均展示','support':'图2A的12PDO/比较；图2B的全部11签名×两方法×两基因集×两rank universe；基因交集另列','counter_or_missing':'同PDO重复计算不独立；5-FU/伊立替康缺替代来源；通路及基因不是同一层面','maximum_claim':'当前数据中细胞分组可随签名来源变化，而部分状态相关通路保留','cannot_claim':'来源可互换；低相关证明所有候选无效；富集证明药效；独立复现','independent_evidence_needed':'冻结签名后的独立样本关联复现及真实反应验证；机制另需功能证据','placement':'主干图2；全部基因/通路补充'}]
pd.DataFrame(boundaries).to_csv(T/'core_claim_boundaries.csv',index=False,encoding='utf-8-sig')

# Two traceable draft paragraphs. Human verification is intentionally pending.
para1='在12个PDAC PDO的46,693个既有QC细胞中，我们复用预先固定的PDO内相对预测S/R分组，观察到分组与周期表达程序的关联。UCell下，吉西他滨、伊立替康和奥沙利铂的S−R均值分别为0.094（95% PDO bootstrap CI 0.075–0.113）、0.188（0.167–0.210）和0.140（0.117–0.164），均为12/12 PDO正向；厄洛替尼为−0.232（−0.253至−0.213），12/12负向，Beyondcell均保留上述四药的PDO方向。5-FU的UCell仅7/12 PDO为正，紫杉醇的Beyondcell区间跨0，提示方法依赖。厄洛替尼签名含78个周期程序基因，其中77个属于负向臂；分别加入周期协变量后，上述四药的基因效应模式与主模型rho为0.107–0.331。因此，这些结果支持预测分组与周期状态的探索性关联，同时保留评分定义和调整敏感性的解释边界（图1）。'
para2='签名来源稳定性在不同证据层级上并不一致。紫杉醇PRISM相对CTRP的PDO内评分rho中位数为UCell 0.0165、Beyondcell −0.1297，其基因logFC与主模型rho为−0.0999和−0.0901；然而，两来源、两方法的E2F/G2M均保持正向富集，移除全部11条签名输入后仍达到原探索性BH<0.05。厄洛替尼的两个来源保持周期通路负向，吉西他滨的三个来源和奥沙利铂的两个来源保持正向；5-FU及伊立替康无可用替代来源。该观察表明，部分通路关联的保留可与细胞分组的不稳定并存（图2），不能据此确认细胞的真实敏感/耐药状态。移除输入不消除表达分组的选择性；本结果不改变此前实测反应验证未通过冻结门槛的结论。'
paragraphs=[(para1,'C001',['E001','E002','E003','E004']),(para2,'C002',['E001','E004','E005','E006','E007'])]
save('R4_Results草稿.md','# R4 Results 中文草稿\n\n<!-- 待人工证据审阅；仅两段Results，图注及边界另列。 -->\n\n'+'\n\n'.join(x+f' [claim:{cid}] [evidence:{",".join(eids)}]' for x,cid,eids in paragraphs))
entries=[('E001','protocol.json','研究范围、QC细胞数、分组及选择性边界'),('E002','summaries/patient_effect_statistics.csv','kind=program;feature=cycle_program;all six drugs/both methods'),('E003','summaries/signature_state_input_overlap.csv','primary=True;program=cycle_program'),('E004','summaries/contrast_vs_main_concordance.csv','family=technical_mean_cycle_program or alternative_source_*'),('E005','summaries/stability_summary.csv','kind=source;all five alternative signatures/both methods'),('E006','summaries/all_pathways.csv.gz','primary_U25/primary_source_bcs_q25/alternative_source_*;E2F_TARGETS/G2M_CHECKPOINT;both modes'),('E007',str(P/'PharmState-Research/scoring/signature_validation_20261105/decision.json'),'status;primary_result')]
ereg=[]; emap=[]
for eid,rel,loc in entries:
 path=Path(rel) if Path(rel).is_absolute() else OLD/rel
 ereg.append({'evidence_id':eid,'source_type':'report' if path.suffix=='.json' else 'dataset','title':path.name,'authors':[],'year':2026,'identifiers':{},'locator':str(path)+'; '+loc,'confidentiality':'restricted','verification':{'status':'unverified','source_opened':True,'verified_by':'','verified_on':''}})
 emap.append({'evidence_id':eid,'path':str(path),'sha256':sha(path),'row_locator':loc,'human_verification':'pending; machine-read and hash-checked only'})
jsave('writing_evidence/source_manifest.json',{'schema_version':'1.0','sources':ereg})
pd.DataFrame(emap).to_csv(W/'evidence_locations.csv',index=False)
pd.DataFrame([{'claim_id':cid,'section':'R4','claim_kind':'result','claim_text_sha256':hashlib.sha256(' '.join(x.split()).encode()).hexdigest(),'evidence_ids':';'.join(ids),'verification_status':'unverified','uncertainty':'high','analysis_intent':'exploratory'} for x,cid,ids in paragraphs]).to_csv(W/'claims.csv',index=False)
save('writing_evidence/README.md','本目录绑定两段草稿的证据ID、精确文件/行键与句段哈希。源文件已由机器读取；尚无人类作者完成证据核准，不标记verified。原始本地文件没有公开URL，来源标识警告保留。此处仅为R4段落草稿，未补填作者、伦理、资金或投稿声明。严格写作核验预计因人工核准未完成而不通过；不得据此声称稿件已验证。')

save('图注与边界.md',f'''
# R4 图注

图1｜预测分组的周期状态关联及定义/调整边界。A：六药、两评分方法在每个PDO内的周期程序均值S−R；每药每方法12PDO。小点为PDO，灰线连接同一PDO的两方法结果，黑菱形为既有均值，区间为既有95% PDO bootstrap CI；点的横向抖动仅用于显示。周期分数为312个实际匹配基因的平均log1p(CP10k)，不是真实周期相位或药效。B：六条主签名与周期程序的直接基因重叠，正负表示签名臂方向，柱长为基因数。C：加入周期、UMI、检测基因数各单一协变量后，既有全基因logFC与主配对模型的Spearman rho；不是解释方差或因果校正。原模型含12个PDO配对，但逐基因两组的实际计数支持数另列。原QC细胞46,693个，不作为46,693个独立重复。

图2｜来源改变与通路保留分属不同证据层级。A：全部5条替代签名、两评分方法的来源比较；每行12个PDO，点为PDO内共同可评分细胞上的既有Spearman rho。黑菱形为既有中位数，细线为最小至最大范围，**不是置信区间**。sig编号及CTRP/GDSC/PRISM均保留；5-FU和伊立替康无替代来源，未画不存在的比较。B：全部11条签名、两方法、两排序基因集合的既有E2F/G2M NES。红/蓝表示预测S相对R的正/负向富集，黑点为原相应检验族合并BH<0.05；并未新增跨药显著性检验。Inputs removed指从rank universe移除全部11签名的输入基因（原并集4398个symbol），并非重新分组。NES不是PDO均值或带患者CI的药效。ERL厄洛替尼、GEM吉西他滨、IRI伊立替康、OXA奥沙利铂、PAC紫杉醇。通路保留不保证细胞标签或每个基因保留。

图1替代文本：四药的两方法PDO周期差异方向完整一致，厄洛替尼负向，其余三药正向；5-FU和紫杉醇方法间存在差异。厄洛替尼的直接负向输入重叠最多，单独周期调整后的基因模式变化明显。

图2替代文本：紫杉醇来源评分相关接近零或负，其他已比较来源为正；多个来源中E2F/G2M仍保留相同富集方向。5-FU的UCell G2M未获与Beyondcell一致的方向支持。

所有数值复制自旧结果；绘图输入位于 {link('figure_data',F)}。图形已做机器渲染和视觉检查，人工科学与期刊版式审阅待完成。
''')

save('数据字典.md',f'''
# 数据字典与读表规则

- `six_drug_evidence_overview.csv`：六药总览。药物是六种签名对象，n_PDO_model=12为主模型设计数。两种周期均值、既有bootstrap区间、PDO方向计数、方法/来源/状态信息分别列出。
- `six_drug_retention_decisions.csv`：六药主干/补充安排及保留和降级理由。`core_claim_boundaries.csv`逐条列能说、不能说及独立证据缺口。
- `candidate_evidence_matrix.csv`：14521个原候选“药物×基因”条目，`candidate_id=drug|gene`。`logFC`为主edgeR系数；`paired_mean_logCPM_difference`及`paired_t_CI95_*`是另一种PDO配对统计量，不能混称同一效应的估计及区间。
- `n_PDO_detected_either_group`/`both_groups`为基因在至少一组/两组有原始计数的PDO数；`n_PDO_direction_matches_main`为配对表达差异方向与主logFC相同的PDO数，两者不同。`leave_one_PDO_mean_*`只复用旧配对均值的留一检查，未重拟合edgeR。
- `*_status=DIRECTION_SUPPORTED`只表示预期且有数值的既有比较全部同向；不等于显著、独立复现或药效。`INCONSISTENT`至少一项反向；`PARTIAL_SUPPORT_WITH_GAPS`已知项同向但有缺口；`NO_DIRECTION`零效应无方向；`NO_EVIDENCE`未检验/被过滤/缺结果；`NO_AVAILABLE_SOURCE`当前无替代来源。
- `within_state_status`保留全部4状态预期，`within_state_available_status`只在已实施状态内汇总。所有药均有未实施状态，后者不能称完整同状态验证。
- `intersection_*`按说明文档A至F逐项取交集；无替代来源时D至F空值是未知，不是0、否定或通过。B20/30及consensus没有进入该交集。所有新增交集为结果后的描述性整理。
- `candidate_checks_long.csv.gz`为每候选×既有比较的长表（{counts['candidate_comparison_rows']}行），逐行复制reference_logFC、既有合并FDR、配对均值/区间、实际PDO计数支持及源行键。比较未实施或基因过滤时保留空值与原因，绝不补0。
- `candidate_existing_inference_support.csv`分开计数同向、同向且既有FDR<0.05、旧配对CI同向排除0等，帮助避免把方向一致冒充所有比较显著。不同推断量不混用，不新增检验。
- `all_gene_scope_ledger.csv`覆盖98595个“药物×主模型已检验基因”条目，包括未达到原候选规则者，未新增挑选规则。
- `pathway_evidence_matrix.csv`600行=六药×两rank universe×50Hallmark；`pathway_checks_long.csv`9400行=94个计划对比×两universe×50。8199有旧富集结果，1200为12个配对不足对比，1个为基因集覆盖不足。既有方向和既有FDR支持分开。
- `candidate_leading_edge_links.csv`为候选出现在主分析某通路leading edge的关系，保留NES、旧FDR及输入重叠数；不是另一份独立基因验证。`remove_all11_inputs`中输入重叠应为0，但表达选择性仍存在。
- `source_manifest.json`的字典键对应表中`source_id`、`evidence`前缀；`#`后的gene/analysis_id/mode/pathway为定位行键；`source_column`定位宽表列。全部记录绝对路径及SHA256。JSON文档与旧delivery index另有文件级hash。
- `figure_data/`为旧结果的原值子集；`figures/`含PNG和矢量PDF。`writing_evidence/`为两段草稿的证据ID、哈希及待人工核准状态。

全部证据单位限本PDO数据。多个药物、方法、来源及单细胞不是额外独立患者。缺失不推断耐药，预测S/R始终是相对表达组。
''')

save('复现说明.md',r'''
# 仅复现本轮整理

不需要原始矩阵、下载、模型或环境安装。使用已有Python依赖和R绘图环境。下面脚本均只读取旧成果并写入本任务目录；不启动旧分析。

```powershell
Set-Location -LiteralPath 'F:\课题\类器官数据\01_分析型文章与PharmState Atlas\PharmState-Research\exploration\pdac_r4_evidence_synthesis_20261106'
& 'F:\课题\类器官数据\NEW\runtime\cadrres\venv\Scripts\python.exe' 'F:\课题\类器官数据\01_分析型文章与PharmState Atlas\PharmState-Research\exploration\pdac_r4_evidence_synthesis_20261106\synthesize.py'
& 'D:\Env\R-4.4.0\bin\Rscript.exe' 'F:\课题\类器官数据\01_分析型文章与PharmState Atlas\PharmState-Research\exploration\pdac_r4_evidence_synthesis_20261106\plot_synthesis.R'
& 'F:\课题\类器官数据\NEW\runtime\cadrres\venv\Scripts\python.exe' 'F:\课题\类器官数据\01_分析型文章与PharmState Atlas\PharmState-Research\exploration\pdac_r4_evidence_synthesis_20261106\finalize_synthesis.py'
```

脚本输出必须依次完成。输入hash与旧delivery_manifest不一致时停止。绘图抖动随机种子仅控制显示位置，不改变效应或不确定性。R已有C.UTF-8 locale和ggplot2构建版本警告已记录，无安装/升级；使用原生PDF/PNG设备成功输出。图形改动后需重新视觉检查，不能靠脚本成功替代。

严格写作审计会报告人工核准缺失；这是草稿状态，与数值整理通过不同。原实测验证和科学release门禁保持原状。本轮没有GBM、训练/迁移、生产导入、飞书编辑或跨会话消息。
''')

save('README.md',f'''
# PDAC R4 证据收束交付

结论：主干建议保留“预测分组的周期状态关联”和“来源稳定性随细胞/基因/通路层级而变”。基因候选留补充；没有新的药效或机制确认。

1. {link('R4证据收束说明',R/'R4证据收束说明.md')}：六药总览、完整交集及主干/补充理由。
2. {link('两段Results草稿',R/'R4_Results草稿.md')}：逐段证据ID；人工核准待完成。
3. {link('图1：周期状态与输入/调整',R/'figures/R4_Figure1_state_associations.pdf')}；{link('图2：来源与通路层级',R/'figures/R4_Figure2_source_dependence.pdf')}；{link('图注与边界',R/'图注与边界.md')}。
4. {tablink('six_drug_evidence_overview.csv')}；{tablink('six_drug_retention_decisions.csv')}；{tablink('core_claim_boundaries.csv')}。
5. {tablink('candidate_evidence_matrix.csv')}；{tablink('candidate_checks_long.csv.gz')}；{tablink('candidate_existing_inference_support.csv')}；{tablink('pathway_evidence_matrix.csv')}。全部矩阵说明见 {link('数据字典',R/'数据字典.md')}。
6. {link('复现说明',R/'复现说明.md')}、{link('audit.json',R/'audit.json')}、{link('source_manifest.json',R/'source_manifest.json')}、{link('activity_record.json',R/'activity_record.json')}。

只复用已有结果做描述性整理/作图/写稿；原成果只读。本轮新增交集明确为结果后整理，不能当作冻结验证门槛。原实测反应验证未通过的结论保留，release未改，未启动GBM或新分析。
''')

# Draft audit uses the skill's hashing/locator rules; human verification is not fabricated.
scripts=P/'.agents/skills/scientific-writing/scripts'
commands=[('sources_schema',[str(scripts/'validate_manifest.py'),str(W/'source_manifest.json'),'--kind','source']),('claims_strict',[str(scripts/'audit_claims.py'),str(R/'R4_Results草稿.md'),str(W/'claims.csv'),str(W/'source_manifest.json')])]
writing_runs=[]
for label,args in commands:
 proc=subprocess.run([sys.executable,*args],capture_output=True,text=True,encoding='utf-8')
 (W/(label+'.json')).write_text(proc.stdout,encoding='utf-8')
 writing_runs.append({'tool':label,'returncode':proc.returncode,'stderr':proc.stderr})
 if label=='sources_schema':check('writing_source_schema',proc.returncode==0)
 if label=='claims_strict':
  data=json.loads(proc.stdout)
  issues=data.get('issues',[])
  codes={x['code'] for x in issues}
  print('WRITING_AUDIT_CODES',sorted(codes),flush=True)
  check('draft_hashes_and_ids_no_mismatch',not any(('HASH' in x or 'UNKNOWN' in x or 'INVALID' in x or 'MISSING_CLAIM' in x) for x in codes))
  check('human_verification_not_fabricated','CLAIM_NOT_VERIFIED' in codes)
jsave('writing_evidence/audit_execution.json',writing_runs)
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
jsave('audit.json',{'completed_utc':now,'status':'PASS_DESCRIPTIVE_SYNTHESIS_CHECKS_ONLY','counts':counts,'checks':checks,'new_statistical_tests':0,'new_models':0,'new_scores':0,'new_enrichment_runs':0,'new_inferential_CI':0,'visual_review':'Final two PNGs inspected by assistant after label fixes; review bound to current PNG hashes in visual_review.json. No human scientific signoff claimed.','human_manuscript_verification':'PENDING','old_response_validation_changed':False,'release_changed':False,'GBM_started':False})
skillpaths=['scientific-critical-thinking','scientific-writing','scientific-visualization']
jsave('activity_record.json',{'completed_utc':now,'task':'Existing PDAC R4 evidence synthesis','authorization':str(P/'PharmState-Research/progress/feishu_results_sync_20261106/r4_execution_handoff.md'),'skills':[{'name':s,'path':str(P/'.agents/skills'/s/'SKILL.md'),'sha256':sha(P/'.agents/skills'/s/'SKILL.md'),'actually_used':True} for s in skillpaths],'input_manifest':'source_manifest.json','output_manifest':'delivery_manifest.json','acceptance':'Local descriptive audit passed; core claims and limits drafted; human source verification pending. No efficacy validation implied.','supervision':'This branch is not registered; no self-enrollment or writes to other registered tasks. Local actual activity record only.','notifications':'No Feishu edits or cross-thread messages per handoff.','scientific_agent_skills_citation':'https://doi.org/10.48550/arXiv.2609.00065'})
files=[{'path':p.relative_to(R).as_posix(),'size_bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(R.rglob('*')) if p.is_file() and p.name!='delivery_manifest.json']
jsave('delivery_manifest.json',{'created_utc':now,'scope':'Existing-result synthesis only','files':files})
print(json.dumps({'counts':counts,'checks_passed':len(checks),'output_files':len(files)+1},ensure_ascii=False),flush=True)
