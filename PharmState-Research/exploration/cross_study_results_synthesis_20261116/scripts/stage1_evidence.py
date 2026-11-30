from __future__ import annotations

import hashlib
import json
from datetime import datetime,timezone
from pathlib import Path

import numpy as np
import pandas as pd

TASK=Path(__file__).resolve().parents[1]
EXP=TASK.parent
BASE=EXP.parent
PROJECT=BASE.parent
PIL=EXP/'cross_cancer_state_pilot_20261109'
REF=EXP/'cross_cancer_state_refinement_20261110'
IND=EXP/'cross_cancer_independent_validation_20261110'
CO=EXP/'pdac_oxaliplatin_cooccurrence_20261113'
PDAC=EXP/'pdac_predicted_sr_20261105'
VAL=BASE/'scoring/signature_validation_20261105'
SYNC=BASE/'progress/feishu_independent_validation_sync_20261113'


def sha(p:Path)->str:
    h=hashlib.sha256()
    with p.open('rb') as f:
        for x in iter(lambda:f.read(4*1024*1024),b''):h.update(x)
    return h.hexdigest()


def load(p:Path)->pd.DataFrame:return pd.read_csv(p,encoding='utf-8-sig')
def csvout(d:pd.DataFrame,p:Path)->None:d.to_csv(p,index=False,encoding='utf-8-sig')
def safe(x)->str:return 'NA' if pd.isna(x) else str(x)
def fmt(x,places=4)->str:return 'NA' if pd.isna(x) else f'{float(x):.{places}f}'


def main()->None:
    if (TASK/'checks/stage1_receipt.json').exists():raise RuntimeError('Stage 1 already exists: inspect before reuse')
    for d in ['checks','tables','figures','logs','scripts','stage1','inputs']:(TASK/d).mkdir(exist_ok=True)
    source_files=[
      PROJECT/'AGENTS.md',BASE/'README.md',BASE/'current_repair_release.json',BASE/'cohort/eligibility_errata_20261104.json',
      BASE/'supervision/POLICY.md',BASE/'supervision/registry.json',BASE/'progress/下一步执行指令_Results整合与共现收尾_20261116.md',
      PIL/'五套数据分工与资格表.csv',PIL/'数据字典与固定面板.md',PIL/'首轮结论与下一步.md',PIL/'跨研究_药物_状态_证据表.csv',PIL/'tables/all24_observation_qualification.csv',
      REF/'完整条件关联证据表.csv',REF/'逐供者效应.csv',REF/'额外状态候选判定.csv',REF/'consistency_manifest.json',REF/'结论与下一步.md',
      IND/'metadata/units.csv',IND/'results_20261113/主要周期结果_M1.csv',IND/'results_20261113/奥沙利铂非周期结果_M2.csv',IND/'results_20261113/供者级效应明细.csv',IND/'repair_20261113/checks/delivery_audit.json',
      CO/'方案.md',CO/'protocol.json',CO/'结论与证据.md',CO/'核对记录及局限.md',CO/'checks/final_acceptance.json',CO/'results/逐供者共现完整表.csv',CO/'results/供者共同支持与不可比较表.csv',CO/'results/逐供者分位线与边界表.csv',CO/'results/研究内供者等权共现汇总.csv',CO/'results/同供者版本变化汇总.csv',CO/'results/固定集合重叠汇总.csv',
      PDAC/'summaries/stability_summary.csv',PDAC/'summaries/cross_drug_overlap_summary.csv',PDAC/'group_summary.csv',VAL/'global_validation.csv',VAL/'protocol.json',VAL/'algorithm_crosscheck.json',VAL/'验证报告.md',
      SYNC/'evidence_audit.json',SYNC/'document_final.json']
    sources=[]
    for p in source_files:
        assert p.is_file(),str(p)
        sources.append({'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p),'use':'coordination context only' if p.parent==SYNC else 'actual project evidence or entry'})
    (TASK/'inputs/stage1_source_manifest.json').write_text(json.dumps(sources,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    f=load(PIL/'五套数据分工与资格表.csv')
    assert len(f)==5 and int(f.registered_cells.sum())==127049 and int(f.registered_culture_units.sum())==91
    unit=load(IND/'metadata/units.csv')
    assert len(unit)==8 and unit.groupby('dataset_id').size().to_dict()=={'GSE185214':4,'GSE297148':4}
    assert unit.groupby('dataset_id').n_cells.sum().to_dict()=={'GSE185214':9504,'GSE297148':37829}
    data_rows=[]
    for z in f.itertuples(index=False):
        data_rows.append({'研究':z.dataset_id,'研究模型':z.model,'登记培养或来源单位':int(z.registered_culture_units),'研究内登记供者':int(z.total_donors),'登记细胞或核':int(z.registered_cells),'主要条件单位':int(z.main_condition_units),'主要条件供者':int(z.main_condition_donors),'主要条件细胞或核':int(z.main_condition_cells),'实际结果供者':'HOLD' if z.dataset_id=='GSE120065' else f'{z.final_main_donors_min}–{z.final_main_donors_max}，逐比较','尺度':z.scale,'用途':z.allowed_use,'界限':z.limits,'来源文件':str(PIL/'五套数据分工与资格表.csv')})
    data_rows.extend([
      {'研究':'GSE185214','研究模型':'GBM untreated baseline suspension GBO','登记培养或来源单位':4,'研究内登记供者':4,'登记细胞或核':9504,'主要条件单位':4,'主要条件供者':4,'主要条件细胞或核':9504,'实际结果供者':'周期M1：0–3/4，逐比较','尺度':'whole-cell raw UMI','用途':'新GBM供者描述性方向检查','界限':'按公开ID排除已用8167；未作基因组同一性鉴定；不与其他研究合并','来源文件':str(IND/'metadata/units.csv')},
      {'研究':'GSE297148','研究模型':'primary PDAC PDO single nuclei','登记培养或来源单位':4,'研究内登记供者':4,'登记细胞或核':37829,'主要条件单位':4,'主要条件供者':4,'主要条件细胞或核':37829,'实际结果供者':'周期M1与奥沙利铂M2：4/4；共现逐项','尺度':'single-nucleus raw UMI','用途':'新PDAC供者方向检查','界限':'作者保留细胞核；无核准恶性身份；未作基因组同一性鉴定','来源文件':str(IND/'metadata/units.csv')}])
    csvout(pd.DataFrame(data_rows),TASK/'tables/R1_数据资格与分母.csv')

    e=[]
    def add(section,claim,dataset,method,denom,effect,limitations,path,selector,wording):
        e.append({'证据ID':f'E{len(e)+1:03d}','章节':section,'结论':claim,'研究':dataset,'方法':method,'供者与单位分母':denom,'效应或记录':effect,'分歧或HOLD':limitations,'实际来源文件':str(path),'表行或筛选列':selector,'允许措辞':wording,'研究者人工核验':'待完成'})
    for z in data_rows:
        add('R1','输入与研究角色',z['研究'],'输入与身份核对',f"登记单位{z['登记培养或来源单位']}；登记供者{z['研究内登记供者']}；主要单位{z['主要条件单位']}",f"细胞/核{z['登记细胞或核']}；{z['尺度']}；{z['实际结果供者']}",z['界限'],z['来源文件'],'dataset_id/units, donor_id, n_cells；分层条件',z['用途'])
    check=json.loads((VAL/'algorithm_crosscheck.json').read_text(encoding='utf-8'))
    add('R2','固定签名和公式数值核对','Krieger2021_PDAC','UCell signed; Beyondcell','36细胞×11签名',json.dumps(check,ensure_ascii=False),'公式核对不等于药效预测有效',VAL/'algorithm_crosscheck.json','max errors, n cells, n signatures','相对预测分数与严格分位组；不能写成实测敏感/耐药')
    stab=load(PDAC/'summaries/stability_summary.csv')
    for z in stab[(stab.kind=='method')&(stab.primary_signature==True)].itertuples(index=False):
        add('R2','两方法细胞排序与尾部重叠',z.drug,'UCell signed vs Beyondcell',f'{int(z.n_PDO)} PDO',f'评分rho中位数={fmt(z.rho_median)}；S Jaccard={fmt(z.S_jaccard_median)}；R Jaccard={fmt(z.R_jaccard_median)}','仅同一数据与签名；不是独立验证',PDAC/'summaries/stability_summary.csv',f'kind=method; primary_signature=True; drug={z.drug}','方法有共识也有分歧，不把标签当真实药敏')
    for z in stab[(stab.kind=='source')&(stab.drug=='paclitaxel')].itertuples(index=False):
        add('R2','固定方法的紫杉醇来源敏感性',z.drug,z.comparison,f'{int(z.n_PDO)} PDO',f'rho中位数={fmt(z.rho_median)}；S Jaccard={fmt(z.S_jaccard_median)}','更换来源不是独立供者；部分药物没有替代来源',PDAC/'summaries/stability_summary.csv',f'kind=source; drug=paclitaxel; comparison={z.comparison}','不同来源对细胞排序及成员选择可不稳定')
    for z in load(VAL/'global_validation.csv').query("endpoint == 'proliferation_inhibition_AUC'").itertuples(index=False):
        add('R2','同PDO实测增殖抑制AUC对照','Krieger2021_PDAC',z.method,f'{int(z.n_PDO)} PDO；{int(z.n_drugs)}药',f'均值rho={fmt(z.mean_spearman_rho)}；供者bootstrap 95% CI [{fmt(z.ci95_low)},{fmt(z.ci95_high)}]；单侧置换P={fmt(z.permutation_p_one_sided)}','回顾性同株系；未满足既定实测验证门槛',VAL/'global_validation.csv',f'endpoint=proliferation_inhibition_AUC; method={z.method}','限制实测药敏主张，不抹去表达分组的探索性结果')
    orig=load(PIL/'跨研究_药物_状态_证据表.csv')
    orig=orig[(orig.is_main==True)&(orig.primary_signature==True)&(orig.version=='common_raw4')&(orig.program=='cycle_program')]
    for z in orig.itertuples(index=False):
        add('R3','六药首轮周期关联（包含不可比较）',z.dataset_id,z.method,f'{int(z.n_eligible_donors)}/{int(z.n_planned_donors)}供者；{int(z.n_eligible_units)}单位',f'{z.drug} S−R={fmt(z.mean_S_minus_R)}；正{int(z.n_positive)}负{int(z.n_negative)}；q={fmt(z.new_family_BH_q)}',safe(z.missing_or_excluded_reasons),PIL/'跨研究_药物_状态_证据表.csv',f'is_main=True; primary_signature=True; version=common_raw4; program=cycle_program; dataset_id={z.dataset_id}; drug={z.drug}; method={z.method}','原始周期程序的相对表达方向；完整检验族不可简化')
    sids=['sig-21304','sig-20898','sig-21426']
    rc=load(REF/'完整条件关联证据表.csv');rc=rc[(rc.model=='M1')&(rc.program=='cycle_program')&(rc.version=='common_raw4')&(rc.cohort=='all')&(rc.signature_id.isin(sids))]
    assert len(rc)==24
    for z in rc.itertuples(index=False):
        add('R3','深度调整周期表达关联',z.dataset_id,z.method,f'{int(z.n_eligible_donors)}/{int(z.n_planned_donors)}供者；{int(z.n_eligible_units)}单位',f'{z.signature_id} M1均值={fmt(z.mean_effect)}；范围[{fmt(z.donor_min)},{fmt(z.donor_max)}]；正{int(z.n_positive)}负{int(z.n_negative)}；q={fmt(z.q)}',safe(z.missing_or_excluded_reasons),REF/'完整条件关联证据表.csv',f'dataset_id={z.dataset_id}; signature_id={z.signature_id}; method={z.method}; cohort=all; version=common_raw4; program=cycle_program; model=M1','深度条件下研究内方向；不同模型/方法不得合并供者')
    ni=load(IND/'results_20261113/主要周期结果_M1.csv');assert len(ni)==12
    for z in ni.itertuples(index=False):
        add('R3','新增独立供者周期方向',z.dataset_id,z.method,f'{int(z.n_donors_with_estimable_effect)}/{int(z.n_planned_donors)}供者',f'{z.signature_id} M1均值={fmt(z.mean_donor_effect)}；范围[{fmt(z.donor_effect_min)},{fmt(z.donor_effect_max)}]；预设方向{int(z.k_expected_direction)}/{int(z.n_direction_comparable)}',f'HOLD行={int(z.n_hold_rows)}；GSE297148 oxaliplatin UCell 0073去输入翻向；GSE185214实际分母依方法而变',IND/'results_20261113/主要周期结果_M1.csv',f'dataset_id={z.dataset_id}; signature_id={z.signature_id}; method={z.method}; model=M1; version=common_raw4','新供者小样本描述性支持或HOLD，非确认性通过')
    for file,label,nexpected in [(PIL/'tables/all24_observation_qualification.csv','首轮完整候选门槛',24),(REF/'额外状态候选判定.csv','补充非周期候选门槛',9)]:
        q=load(file);assert len(q)==nexpected
        add('R3',label,'原跨研究候选','原冻结检验与门槛',f'{nexpected}个候选',f'0/{nexpected}通过全部门槛','不把未通过当无生物学关联；本轮不改判',file,'全部候选原始分类与原因','保留0/24、0/9，新的方向观察不重新改判')
    r4=load(REF/'完整条件关联证据表.csv');r4=r4[(r4.dataset_id=='Krieger2021_PDAC')&(r4.signature_id=='sig-21426')&(r4.method.isin(['ucell_signed','bcs']))&(r4.cohort=='all')&(r4.version=='common_raw4')&(r4.program.isin(['EMT_program','hypoxia_program','apoptosis_program']))&(r4.model=='M2')]
    assert len(r4)==6
    for z in r4.itertuples(index=False):
        add('R4','先导奥沙利铂非周期程序条件关联',z.dataset_id,z.method,f'{int(z.n_eligible_donors)}/{int(z.n_planned_donors)}供者；{int(z.n_eligible_units)}单位',f'{z.program} M2均值={fmt(z.mean_effect)}；范围[{fmt(z.donor_min)},{fmt(z.donor_max)}]；负{int(z.n_negative)}；q={fmt(z.q)}',safe(z.missing_or_excluded_reasons),REF/'完整条件关联证据表.csv',f'dataset_id=Krieger2021_PDAC; sig-21426; {z.method}; {z.program}; common_raw4; model=M2','同一支持细胞上条件表达差；不解释为药效/机制')
    for z in load(IND/'results_20261113/奥沙利铂非周期结果_M2.csv').itertuples(index=False):
        add('R4','新供者奥沙利铂非周期方向或HOLD',z.dataset_id,z.method,f'{int(z.n_donors_with_estimable_effect)}/{int(z.n_planned_donors)}供者',f'{z.program} M2均值={fmt(z.mean_donor_effect)}；范围[{fmt(z.donor_effect_min)},{fmt(z.donor_effect_max)}]；负{int(z.negative_donors)}',f'HOLD行={int(z.n_hold_rows)}；GBM0/4不等于反向',IND/'results_20261113/奥沙利铂非周期结果_M2.csv',f'dataset_id={z.dataset_id}; sig-21426; {z.method}; {z.program}; model=M2','新PDAC四供者描述方向；新GBM无共同支持时不可比较')
    ce=load(CO/'results/研究内供者等权共现汇总.csv');ce=ce[(ce.event=='joint_low')&(ce.variant.isin(['fixed_full','exclusive3_remove_all11']))]
    assert len(ce)==8
    for z in ce.itertuples(index=False):
        add('R4','实际相对低位同细胞比例与旧线性条件关联',z.dataset_id,z.method,f'原始{int(z.raw_estimable_donors)}/{int(z.planned_donors)}；线性M2 {int(z.conditional_estimable_donors)}/{int(z.planned_donors)}',f'{z.variant}；S/R比例均值={fmt(z.mean_S_fraction)}/{fmt(z.mean_R_fraction)}；M2均值={fmt(z.mean_conditional_M2)}；正{int(z.positive_conditional_donors)}负{int(z.negative_conditional_donors)}',f'原支持HOLD={int(z.HOLD_full_donors)}；零事件模型HOLD={int(z.HOLD_conditional_only_donors)}；线性拟合可超0–1',CO/'results/研究内供者等权共现汇总.csv',f'dataset_id={z.dataset_id}; method={z.method}; event=joint_low; variant={z.variant}','后设探索终点；原始比例不是调整后概率；不推断机制')
    add('R4','固定程序、签名输入的直接交集','两项既有PDAC','固定集合','EMT 194；hypoxia 190；apoptosis 159','两两16、18、15；三者共5；与11签名输入分别59、46、43','缩减版本重定阈值；无药效贡献或因果解释',CO/'results/固定集合重叠汇总.csv','set_a/set_b/n_intersection/genes','表达共同基因及输入重叠，保留同细胞分歧')
    evidence=pd.DataFrame(e);csvout(evidence,TASK/'结论与证据对应表.csv');csvout(evidence,TASK/'stage1/结论与证据对应表_模型前.csv')

    old=load(REF/'逐供者效应.csv');old=old[(old.model=='M1')&(old.program=='cycle_program')&(old.version=='common_raw4')&(old.cohort=='all')&(old.signature_id.isin(sids))].copy()
    old=old.rename(columns={'effect':'donor_effect','n_planned_units':'n_units','n_S':'n_S_cells','n_R':'n_R_cells','excluded_reasons':'hold_reason'})
    old['study_origin']='prior';old['source_file']=str(REF/'逐供者效应.csv')
    new=load(IND/'results_20261113/供者级效应明细.csv');new=new[(new.model=='M1')&(new.program=='cycle_program')&(new.version=='common_raw4')&(new.cohort=='all')&(new.signature_id.isin(sids))].copy()
    new=new.rename(columns={'donor_mean_effect':'donor_effect','n_units_with_effect':'n_eligible_units','supported_S_cells':'n_S_cells','supported_R_cells':'n_R_cells','hold_reasons':'hold_reason'})
    new['study_origin']='new_independent_donor';new['source_file']=str(IND/'results_20261113/供者级效应明细.csv')
    cols=['dataset_id','donor_id','signature_id','method','donor_effect','n_units','n_eligible_units','n_S_cells','n_R_cells','hold_reason','study_origin','source_file']
    donor=pd.concat([old[cols],new[cols]],ignore_index=True);assert len(donor)==228 and not donor.duplicated(['dataset_id','donor_id','signature_id','method']).any()
    donor['status']=np.where(donor.donor_effect.notna(),'estimable','HOLD')
    csvout(donor,TASK/'tables/R3_逐供者周期源数据.csv')

    skeleton='''# R1–R4 Results 骨架（模型检查之前）

这是已看过先导结果的探索性整合；独立供者方向检查已经完成。各段结论以本目录 `stage1/结论与证据对应表_模型前.csv` 和实际源表为准，不能把旧稿的“尚未复现”当作现状。

## R1 数据资格与研究边界

一句话：五套既有项目输入承担不同角色，两套新研究提供小样本新供者方向检查；培养单位、供者及细胞/细胞核不能混为一类。

段1交代既有五套研究的登记单位、研究内供者键、细胞及尺度：PDAC先导12/12/46693；GBM173 57/10/35395；GBM141 8/3/38602；HGSC 7/5/5743；CRC 7/4/616、TPM且每单位88，评分和比较HOLD。再列各自主要条件和实际可估计分母，不能把登记数量当有效分析分母。

段2交代新增GBM GSE185214 4位/4单位/9504细胞、PDAC GSE297148 4位/4单位/37829细胞核；各独立研究分开解释，供者身份按公开记录核对但未做基因组身份鉴定。PDAC恶性身份尚未核准。输入数值验收不等于真实药敏或生物学验证。

## R2 相对预测分组与稳定性

一句话：固定分组可以被重复计算，但不同方法和来源选择的细胞并不总相同。

段1说明固定六药11签名、UCell signed与Beyondcell、原单位内严格25%尾部、并列/不可评分单列；相同单位内Q20/Q30阈值敏感性是嵌套，不是独立复现。用各药方法rho/Jaccard和紫杉醇固定方法换来源的实际表格说明分歧。

段2保留12个PDAC PDO六药72小时增殖抑制AUC实测参照的原rho、供者区间及置换P；未通过实测药敏验证不能反向否认表达组探索。固定分位标签不可当患者耐药负担，药物群体重叠不能当交叉耐药。

## R3 共同周期状态与独立方向支持

一句话：三个指定签名对应的周期方向在部分不同研究及新供者中重复，实际分母和方法支持不完全相同。

段1保留首轮六药的周期方向及方法差异：erlotinib负、irinotecan和oxaliplatin正是主要观察；5-FU、paclitaxel、gemcitabine须保留方法或供者数限制。引用原供者间区间与原检验族，不把0/24改成通过。

段2使用M1深度条件模型和逐供者效应，区分Krieger、GBM173主研究，GBM141及HGSC描述用途；补充新PDAC三签名两方法4/4主版方向，以及新GBM irinotecan 3/4、oxaliplatin依方法1–2/4、erlotinib M1 0/4不可比较。注明新PDAC 0073 UCell去输入后小效应翻向。原0/24、0/9保持。

## R4 PDAC 奥沙利铂案例及解释边界

一句话：三个固定非周期表达程序和同细胞相对低位组合在两项PDAC研究中有局部观察，但共享RNA、基因重叠与模型限制仍约束解释。

段1先报告先导PDAC原M2三程序负向、GBM新数据M2 0/4 HOLD、新PDAC四供者方向；按原研究及方法分别报告，不归因癌种。随后将同细胞共现标为独立方向验证之后提出的探索性终点，主文优先实际S/R比例，展示p100方法分歧及零事件/支持HOLD。

段2报告完整基因交叠和已固定排除共享基因及11签名输入的同供者敏感性；阈值随版本重定，不能把差异当药效贡献。新的唯一二元模型检查尚未运行：冻结后补全64个计划位置，原比例、旧线性系数及二元标准化概率差必须在同供者上对照；不稳定时只作比例描述。

主图拟为R3六研究分层逐供者周期方向、R4逐供者实际比例及模型对照；方法、HOLD及单细胞/单核均须明确。没有药物特异、因果机制或真实药敏主张。
'''
    (TASK/'stage1/R1–R4_Results骨架_模型前.md').write_text(skeleton,encoding='utf-8')
    stamp=datetime.now(timezone.utc).isoformat()
    receipt={'utc':stamp,'status':'STAGE1_EXISTING_EVIDENCE_COMPLETE','n_evidence_rows':len(evidence),'n_cycle_donor_rows':len(donor),'input_sources':len(sources),'evidence_csv_sha256':sha(TASK/'stage1/结论与证据对应表_模型前.csv'),'outline_sha256':sha(TASK/'stage1/R1–R4_Results骨架_模型前.md'),'cycle_source_sha256':sha(TASK/'tables/R3_逐供者周期源数据.csv'),'new_binary_outcomes_or_fits_before_stage1':False,'prior_0_24_0_9':'preserved','coordination_sync':'context only; not used in place of actual evidence'}
    (TASK/'checks/stage1_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    skills=[]
    for name in ['scientific-writing','statistical-analysis']:
        p=PROJECT/'.agents'/'skills'/name/'SKILL.md';skills.append({'path':str(p),'sha256':sha(p)})
    event={'event_id':'cross_study_synthesis_20261116_stage1','utc':stamp,'phase':'existing evidence and R1-R4 outline before binary protocol','skills':skills,'inputs':[str(x) for x in source_files],'outputs':['stage1/结论与证据对应表_模型前.csv','stage1/R1–R4_Results骨架_模型前.md','tables/R3_逐供者周期源数据.csv'],'acceptance':{'status':'documented','scope':'source-linked evidence and skeleton; author scientific review pending'},'notification':'local only; no Feishu and no other-session contact'}
    (TASK/'activity_log.jsonl').write_text(json.dumps(event,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps(receipt,ensure_ascii=False,indent=2),flush=True)


if __name__=='__main__':main()
