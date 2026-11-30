from __future__ import annotations
import hashlib,json,os
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];os.chdir(ROOT)
PROJECT=ROOT.parent.parent
PIL=ROOT.parent/'cross_cancer_state_pilot_20261109'
CO=ROOT.parent/'pdac_oxaliplatin_cooccurrence_20261113'
CTRL=ROOT.parent/'pdac_r4_source_matched_controls_20261106'
sources=[PIL/'跨研究_药物_状态_证据表.csv', ROOT.parent/'cross_cancer_state_refinement_20261110/组成敏感性.csv', ROOT.parent/'pdac_predicted_sr_20261105/summaries/signature_state_input_overlap.csv', CO/'results/同供者版本变化汇总.csv', CTRL/'decision.json',CTRL/'tables/primary_empirical_comparisons.csv',CTRL/'tables/all_source_gene_effect_correlations.csv',CTRL/'tables/real_actual_LOO_targets.csv',CTRL/'tables/real_vs_existing_pathway_checks.csv',CTRL/'报告.md']
def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for chunk in iter(lambda:f.read(4*1024*1024),b''):h.update(chunk)
 return h.hexdigest()
Path('inputs/extra_source_manifest.json').write_text(json.dumps([{'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sources],ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
prior=pd.read_csv('stage1/结论与证据对应表_模型前.csv').fillna('');assert len(prior)==143
s=pd.read_csv('tables/共现二元模型_同供者汇总.csv');rows=[]
def add(claim,study,method,denom,effect,hold,source,selection,wording):
 rows.append({'证据ID':f'E{144+len(rows):03d}','章节':'R4','结论':claim,'研究':study,'方法':method,'供者与单位分母':denom,'效应或记录':effect,'分歧或HOLD':hold,'实际来源文件':str(source),'表行或筛选列':selection,'允许措辞':wording,'研究者人工核验':'待完成'})
for r in s.itertuples(index=False):
 add('同供者实际比例、旧线性与新二元模型对照',r.dataset_id,r.method,f'{int(r.n_paired)}/{int(r.n_planned)}供者；实际比例{int(r.n_observed)}/{int(r.n_planned)}',f'{r.variant}；原始差均值={r.raw_mean:.8f}；线性M2={r.linear_mean:.8f}；logit标准化差={r.logit_mean:.8f}，范围[{r.logit_min:.8f},{r.logit_max:.8f}]；正{int(r.logit_positive)}负{int(r.logit_negative)}；与线性同向{int(r.linear_logit_same_sign)}/{int(r.n_paired)}',f'支持不足{int(r.n_HOLD_prior_support)}；零事件{int(r.n_HOLD_prior_zero_event)}；其他{int(r.n_HOLD_other)}；供者等权',ROOT/'tables/共现二元模型_同供者汇总.csv',f'dataset_id={r.dataset_id}; method={r.method}; variant={r.variant}; n_paired; raw_mean; linear_mean; logit_mean; logit_min; logit_max; counts','后设探索性条件关联；新模型不是校准或因果证明')
add('p100两种方法的实际方向分歧','Krieger2021_PDAC','UCell signed / Beyondcell','同一供者两方法；fixed_full','UCell 原始 -0.6749 pp、线性 -0.5523 pp、logit -0.5423 pp；Beyondcell 原始 +3.2132 pp、线性 +4.0606 pp、logit +3.8158 pp','数值靠近零且方法依赖，不解释为相反机制',ROOT/'tables/共现二元模型_64项逐供者结果及诊断.csv','unit_id=p100; variant=fixed_full; raw_S_minus_R/conditional_M2/standardized_difference','供者方向分歧且估计幅度不同')
add('完整与缩减程序版本的同供者敏感性','两项PDAC','UCell signed / Beyondcell','Krieger UCell/Beyondcell 各8/12；GSE297148各4/4','新PDAC旧线性UCell +7.05→+2.80 pp；Beyondcell +8.29→+3.34 pp；Krieger 7/8与8/8为正','缩减集合用其版本专属分位线，不可解释为机制贡献',''+str(CO/'results/同供者版本变化汇总.csv'),'variant=exclusive3_remove_all11; paired_estimable_donors; mean_full_on_paired; mean_variant_on_paired; variant_positive/negative','同供者敏感性描述，非独立复现或药效贡献')
add('既有紫杉醇匹配参照的解释边界','Krieger2021_PDAC','两来源、两方法、两套199对','12 PDO；398对随机匹配；48次真实留一','表达匹配 4/199 达真实主指标；再匹配周期相关 78/199；最弱原组合7/12同向','只限制原紫杉醇第二条药物特异性分支；不证明完全没有药物生物学，也不外推其他药物',CTRL/'decision.json','controls[].family,n_observed_at_least_real,B; n_expected_LOO; minimum_real_n_positive','该周期匹配参照未显示额外性；随机抽样范围不是患者效应区间')
add('固定方法换紫杉醇来源的基因效应相关','Krieger2021_PDAC','Beyondcell；CTRP vs PRISM','12 PDO；完整背景16249共同基因','rho_logFC=-0.4582614','旧 -0.0901 的参照同时变更了方法；不能混用',CTRL/'tables/all_source_gene_effect_correlations.csv','pair_id=real; method=bcs; mode=full; rho_logFC','同一批PDO的来源敏感性，不是独立样本复现')
add('阈值和既有事件重建核对','两项PDAC','相同共同支持；已冻结方案','64位置；62有原支持；186条分位线核对','12项恢复写出精度后旧计数一致；54模型可估计；8原零事件HOLD；2原支持不足HOLD','未改变分组或原阈值选择；恢复为原type-7数值',''+str(ROOT/'checks/event_reconstruction_64.csv'),'case_id, reconstruction_status, threshold_mode; checks/threshold_precision_audit.csv','数值核对不代表生物学验证')
add('紫杉醇16项NES重现与多重比较范围','Krieger2021_PDAC','两来源、两方法、两通路、两背景','12 PDO；16个相关比较视角','旧16个NES差值均为0；新pair-universe FDR <0.05为15/16；旧pooled-family为16/16','同一批PDO相关比较；不同FDR范围不可混作独立重复',CTRL/'tables/real_vs_existing_pathway_checks.csv','NES_abs_difference; new_pair_universe_FDR; pooled_family_FDR','数值重现；校正范围差异明确，非16次独立复现')
add('同供者两程序版本的二元模型敏感性','两项PDAC','UCell signed / Beyondcell','Krieger每方法8/12；GSE297148每方法4/4','新PDAC：UCell +7.05→+2.84 pp；Beyondcell +8.19→+3.35 pp，缩减版均4/4正；先导缩减版7/8、8/8正','使用同供者同支持及各版本原分位线；缩减前后目标发生变化',ROOT/'tables/两程序版本_相同供者二元模型汇总.csv','dataset_id,method,n_matched_donors,full_mean,reduced_mean,reduced_positive,reduced_negative','后设敏感性，不是共享基因药效贡献')
add('可估计模型中的稀少事件限制','两项PDAC','二元logit','54可估计供者×方法×版本位置；16位供者以内','9/54 的一组仅1个事件，13/54 的一组最多2个事件','数值诊断通过不等于估计精确；原方案无额外事件数门槛，未事后改判HOLD',ROOT/'tables/共现二元模型_64项逐供者结果及诊断.csv','fit_status=ESTIMABLE; n_event_S,n_event_R；按case计数','保留逐项人数、诊断及不确定性；不能宣称概率已校准')
add('GBM173作者标注恶性子集的配对敏感性','GSE173278','UCell signed，M1','厄洛替尼与伊立替康各7位供者19单位；奥沙利铂5位17单位','全群体→作者malignant配对均值依次 −0.2003→−0.1981；+0.1599→+0.1504；+0.0970→+0.0926','使用原S/R标签；子集并未增加供者；仅作者注释不是项目对所有PDAC身份的核准',ROOT.parent/'cross_cancer_state_refinement_20261110/组成敏感性.csv','method=ucell_signed; program=cycle_program; A_model=B_model=M1; comparison=composition; n_common_donors; A_common_mean; B_common_mean','作者标注子集内的配对敏感性，非独立复现')
add('新PDAC 0073周期缩减版本方向变化','GSE297148','UCell signed；sig-21426','1位供者；M1周期；同原标签','common_raw4 +0.002304；common_raw4_remove_all11 −0.003367','单供者小效应，不能推断相反机制',ROOT.parent/'cross_cancer_independent_validation_20261110/results_20261113/供者级效应明细.csv','donor_id contains CSHL-0073; model=M1; method=ucell_signed; signature_id=sig-21426; version; donor_mean_effect','主版本4/4同向；去输入版本3/4，同向并非在所有定义下成立')
add('既有不同药物预测群体的重叠','Krieger2021_PDAC','UCell signed；固定主签名','12 PDO逐单位Jaccard后取中位数','厄洛替尼预测S与伊立替康预测S为0.008998；厄洛替尼S与伊立替康R为0.496998','同一细胞的预测组交集并非真实交叉耐药或联用疗效',ROOT.parent/'pdac_predicted_sr_20261105/summaries/cross_drug_overlap_summary.csv','drug_A=erlotinib; drug_B=irinotecan; method=ucell_signed; group_A=pred_S; group_B; median','组成员重叠仅为描述，固定分位不能当患者耐药负担')
add('原PDAC周期程序与评分输入直接重叠','Krieger2021_PDAC','固定主签名','PDAC原生可匹配周期基因集','厄洛替尼与周期重叠78个（上臂1、下臂77）；伊立替康25个（上臂25）','签名与读出的程序共用RNA和基因，去除重叠也无法排除共表达和选择效应',ROOT.parent/'pdac_predicted_sr_20261105/summaries/signature_state_input_overlap.csv','signature_id in sig-21304,sig-20898; program=cycle_program; native_overlap_count/native_up_overlap/native_down_overlap','周期关联含可追溯的定义内成分，不是独立机制证据')
add('首轮周期去签名输入的固定敏感性','PDAC与GBM173','UCell signed / Beyondcell','每签名PDAC 12位、GBM173 7位','固定共同周期程序从312基因去除所有11条签名输入后剩164；三条签名两方法在两主研究供者方向均保留','同研究同供者；缩减集不完整代表原程序，也未解除0/24规则',PIL/'跨研究_药物_状态_证据表.csv','is_main=True; program=cycle_program; signature_id in sig-21304,sig-20898,sig-21426; version=common_raw4_remove_all11','敏感性方向支持，不等于独立复现或药物特异性')
for row in rows:
 if row['证据ID'] in ['E154','E155','E157','E162']:row['章节']='R2'
 if row['证据ID'] in ['E160','E161','E163','E164']:row['章节']='R3'
result=pd.concat([prior,pd.DataFrame(rows)],ignore_index=True);assert not result['证据ID'].duplicated().any()
result.to_csv('结论与证据对应表.csv',index=False,encoding='utf-8-sig')
allprog=pd.read_csv(sources[0]);cycle=allprog[(allprog.is_main==True)&(allprog.primary_signature==True)&(allprog.version=='common_raw4')&(allprog.program=='cycle_program')].copy()
assert len(cycle)==60
cycle.to_csv('tables/R3_首轮六药周期完整表.csv',index=False,encoding='utf-8-sig')
print('Evidence rows:',len(result),'supplementary original 6-drug cycle rows:',len(cycle),flush=True)
