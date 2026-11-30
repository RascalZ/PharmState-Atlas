from __future__ import annotations

import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

TASK=Path(__file__).resolve().parents[1]
PROJECT=TASK.parents[2]
RESULTS=TASK/'results'


def sha(p:Path)->str:
    h=hashlib.sha256()
    with p.open('rb') as f:
        for z in iter(lambda:f.read(4*1024*1024),b''):h.update(z)
    return h.hexdigest()


def write(path:Path,txt:str)->None:path.write_text(txt.strip()+'\n',encoding='utf-8')
def read(name:str)->pd.DataFrame:return pd.read_csv(RESULTS/name)
def rate(x:float)->str:return f'{100*x:.1f}%'
def pp(x:float)->str:return f'{100*x:+.1f}'
def pname(x:str)->str:return {'EMT_program':'间质样','hypoxia_program':'缺氧','apoptosis_program':'凋亡'}[x]
def studyname(x:str)->str:return {'Krieger2021_PDAC':'Krieger 先导（细胞）','GSE297148':'GSE297148 独立供者（细胞核）'}[x]
def methodname(x:str)->str:return {'ucell_signed':'UCell signed','bcs':'Beyondcell'}[x]


def main()->None:
    protocol=json.loads((TASK/'protocol.json').read_text(encoding='utf-8'))
    freeze=json.loads((TASK/'checks/freeze_receipt.json').read_text(encoding='utf-8'))
    assembly=json.loads((TASK/'checks/assembly_audit.json').read_text(encoding='utf-8'))
    direct=json.loads((TASK/'checks/event_direct_lm_audit.json').read_text(encoding='utf-8'))
    prep=json.loads((TASK/'checks/selected_gene_preparation.json').read_text(encoding='utf-8'))
    assert sha(TASK/'protocol.json')==freeze['protocol_sha256'] and assembly['status']=='PASS_NUMERIC_AND_COMPLETENESS_ONLY'
    assert direct['status']=='PASS_NUMERIC_ONLY' and direct['rows']==248 and prep['n_pass']==16
    summary=read('研究内供者等权共现汇总.csv');event=read('逐供者共现完整表.csv');paired=read('同供者版本变化汇总.csv');cat=read('研究内固定基因贡献分类汇总.csv');ranks=read('研究内固定基因贡献排序_全量.csv');rho=read('程序两两相关完整表.csv');product=read('同组共现与边际乘积描述.csv')
    tbl=[]
    for st in ['Krieger2021_PDAC','GSE297148']:
        for method in ['ucell_signed','bcs']:
            r=summary[(summary.dataset_id==st)&(summary.method==method)&(summary.variant=='fixed_full')&(summary.event=='joint_low')].iloc[0]
            tbl.append(f"| {studyname(st)} | {methodname(method)} | {int(r.raw_estimable_donors)}/{int(r.planned_donors)} | {rate(r.mean_S_fraction)} / {rate(r.mean_R_fraction)} | {int(r.conditional_estimable_donors)}/{int(r.planned_donors)}；正 {int(r.positive_conditional_donors)}、负 {int(r.negative_conditional_donors)} | {pp(r.mean_conditional_M2)}（{pp(r.conditional_min)} 至 {pp(r.conditional_max)}） |")
    ptbl=[]
    for st in ['Krieger2021_PDAC','GSE297148']:
        for method in ['ucell_signed','bcs']:
            r=paired[(paired.dataset_id==st)&(paired.method==method)&(paired.variant=='exclusive3_remove_all11')].iloc[0]
            ptbl.append(f"| {studyname(st)} | {methodname(method)} | {int(r.paired_estimable_donors)}/{int(r.planned_donors)} | {pp(r.mean_full_on_paired)} → {pp(r.mean_variant_on_paired)} | {int(r.variant_positive)} 正、{int(r.variant_negative)} 负 |")
    ctbl=[]
    for p in ['EMT_program','hypoxia_program','apoptosis_program']:
        vals=[]
        for st in ['Krieger2021_PDAC','GSE297148']:
            x=cat[(cat.dataset_id==st)&(cat.method=='ucell_signed')&(cat.program==p)].iloc[0]
            vals.append(f"{rate(x.mean_shared_abs_fraction)} / {rate(x.mean_any11_abs_fraction)}")
        ctbl.append(f'| {pname(p)} | {vals[0]} | {vals[1]} |')
    gtbl=[]
    for p in ['EMT_program','hypoxia_program','apoptosis_program']:
        vals=[]
        for st in ['Krieger2021_PDAC','GSE297148']:
            x=ranks[(ranks.dataset_id==st)&(ranks.method=='ucell_signed')&(ranks.program==p)].sort_values(['rank_by_absolute_mean','gene']).head(3)
            vals.append('、'.join(str(z.gene)+('（+）' if z.mean_contribution_M2>0 else '（−）' if z.mean_contribution_M2<0 else '（0）') for z in x.itertuples()))
        gtbl.append(f'| {pname(p)} | {vals[0]} | {vals[1]} |')
    u100=event[(event.dataset_id=='Krieger2021_PDAC')&(event.unit_id=='p100')&(event.variant=='fixed_full')&(event.event=='joint_low')]
    a=u100[u100.method=='ucell_signed'].iloc[0];b=u100[u100.method=='bcs'].iloc[0]
    both=paired[(paired.dataset_id=='GSE297148')&(paired.method=='ucell_signed')&(paired.variant=='exclusive3_remove_all11')].iloc[0]
    prod=product[(product.dataset_id=='GSE297148')&(product.method=='ucell_signed')&(product.variant=='fixed_full')&(product.event=='joint_low')&(product.prediction_group=='S')].iloc[0]
    full_corr=rho[(rho.variant=='fixed_full')&(rho.status=='eligible')]
    assert len(full_corr)==186 and (full_corr.spearman_rho>0).all()
    negcorr=rho[(rho.variant=='exclusive3_remove_all11')&(rho.spearman_rho<0)].sort_values(['unit_id','method','group'])
    corlines=[f"| {z.unit_id} | {methodname(z.method)} | {z.group} | {pname(z.program_a)}—{pname(z.program_b)} | {z.spearman_rho:.3f} |" for z in negcorr.itertuples()]
    original=event[(event.variant=='fixed_full')&(event.event=='joint_low')&(event.status=='eligible')]
    assert len(original)==27 and int((original.model_prediction_outside_0_1_fraction>0).sum())==27
    oob_mean=original.model_prediction_outside_0_1_fraction.mean();oob_min=original.model_prediction_outside_0_1_fraction.min();oob_max=original.model_prediction_outside_0_1_fraction.max()
    max_error=max(z['max_abs_program_error'] for z in prep['units'] if z['status']=='PASS')
    report=f'''# PDAC 奥沙利铂三程序共现：有限分析结论

**探索性审阅稿；本轮方案是在看过先前结果之后、计算本轮指标之前冻结。** 输入为已分析的 Krieger PDAC 12 位供者单细胞和 GSE297148 4 位供者单核。每项先在供者内计算，再在研究内对供者等权；两研究没有合并凑人数。供者独立性依据公开标识和来源核对，未做基因组身份鉴定；PDAC 尚无核准的恶性细胞专属标签。原 S/R 标签是固定签名的相对预测分组。 [E01,E02]

## 三种程序在同一细胞中是否出现？

将同一个供者、同一种方法、深度和周期共同支持中的预测 S/R 细胞合在一起，分别确定间质样、缺氧、凋亡程序分数的第25百分位。一个细胞三个分数均**严格低于**各自线，记为“三项相对低位”。线对 S/R 两组相同，但不同供者、方法和缩减基因版本各自确定；它描述相对位置，不是绝对表达阈值或已经命名的细胞亚型。 [E01]

两项研究中都观察到这种同细胞组合。在可比较的原始细胞比例中，新 PDAC 的四位供者、两种方法均为预测 S 组更高；Krieger 的 UCell 为 10/11 位更高、1/11 位更低，Beyondcell 为 12/12 位更高。下表的 S/R 比例是**供者等权平均**；M2 为同细胞上加入深度与周期样条后的线性条件系数，单位是百分点。原始比例与 M2 的可估计供者数有时不同，因此不能把两列均值之差直接解释为调整造成的变化。 [E03,E04]

| 研究 | 方法 | 原始比例可比供者 | 平均 S / R 比例 | M2 可估计供者及方向 | M2 供者均值（范围），百分点 |
|---|---|---:|---:|---|---:|
{chr(10).join(tbl)}

以新 PDAC 的 UCell 为例，预测 S 组平均 {rate(prod.mean_observed)} 的可比较细胞满足三项相对低位；同组中三个单项比例的乘积平均为 {rate(prod.mean_product_of_marginals)}。乘积仅是简单记账参照，没有控制共同基因、深度或其他相关性，不能当作正式独立性检验。三个完整程序的两两 Spearman 相关在 31 个可比较的供者×方法组合、两个分组中都为正；它们仍受同一 RNA 输入和共有基因影响。 [E03,E05]

## 哪些分歧和 HOLD 需要保留？

- Krieger 的 p100 是实际方向分歧：UCell 原始 S−R 为 {pp(a.raw_S_minus_R)} 个百分点，M2 为 {pp(a.conditional_M2)}；Beyondcell 原始 S−R 为 {pp(b.raw_S_minus_R)}，M2 为 {pp(b.conditional_M2)}。这是近零或方法依赖的描述，不解释成相反机制。 [E03,E04]
- p003 的 UCell 原 M2 支持细胞只有 S=60、R=91，未满足原先每组至少100的门槛，故共同分析 HOLD；Beyondcell 支持合格。Krieger UCell 的 p047、p089 及 Beyondcell 的 p032、p089 在一个组中三项低位事件为0，原始人数仍如实报告，但按冻结规则条件系数 HOLD；这与支持细胞不足是不同原因。零事件不报条件系数是本轮预设的保守报告规则，并不等于回归在数学上一定算不出来，也不能据此说生物现象不存在。 [E02,E03]
- 固定完整程序的 27 个可估计供者×方法线性模型中，每个模型都有部分拟合值落在0至1之外，比例平均约 {rate(oob_mean)}，范围 {rate(oob_min)}–{rate(oob_max)}。M2 系数因此只用作条件线性关联的近似描述，不写成校准后的概率、因果效应或正式验证。 [E03,E09]
- 同时去掉程序共享基因和11条药物签名输入后，两两相关有以下负向例外；这些是同组内未进一步调整的描述相关，不能按一个数推断机制。完整正向、负向及 HOLD 均在表中。 [E05]

| 供者 | 方法 | 预测组 | 程序对 | Spearman ρ |
|---|---|---|---|---:|
{chr(10).join(corlines)}

## 共同基因和评分输入影响了多少？

固定完整集合中，间质样与缺氧共有16个基因，间质样与凋亡18个，缺氧与凋亡15个；三者共有5个：BGN、DCN、ENO2、IL6、JUN。与奥沙利铂本条签名的输入交集依次为11/194、6/190、8/159；与全部11条固定签名输入的交集依次为59、46、43个。全部名单和上、下臂归属均在重叠表中。 [E06]

在**同一供者、同一支持细胞和原周期协变量**上，同时机械去掉三个程序彼此共享的基因及全部11条签名输入后，三项相对低位的条件方向在新 PDAC 四位供者中两方法均仍为正；UCell 平均系数由 {pp(both.mean_full_on_paired)} 变为 {pp(both.mean_variant_on_paired)} 个百分点。Krieger 的配对情况如下。缩减版本改变了程序基因和各自分位线，因此差值不是“共享基因造成了多少药效”。 [E07]

| 研究 | 方法 | 完整版与缩减版均可估计 | 同供者完整 → 同时去两类基因，M2百分点 | 缩减版方向 |
|---|---|---:|---:|---|
{chr(10).join(ptbl)}

逐基因贡献按同一供者的 M2 系数除以对应固定程序的基因数定义；相加应还原该程序的整体 M2 系数。下表分别是“程序间共享基因”和“11条签名输入基因”占**全部基因贡献绝对值之和**的供者平均比例；两类可能相互重叠，不能相加，也不是药物作用或方差解释比例。 [E08]

| 程序 | Krieger UCell：共享 / 11签名输入（11位） | GSE297148 UCell：共享 / 11签名输入（4位） |
|---|---:|---:|
{chr(10).join(ctbl)}

供者内按绝对贡献最大的10个基因合计，Krieger 三程序平均占约35%–43%，GSE297148 约30%–44%（分母均为该供者该程序的全部基因贡献绝对值之和）。下面是各研究内 UCell 的**供者平均有符号贡献的绝对值**排前三的固定基因；正负号指 S−R 方向。两项研究的排序不完全相同，且有个别基因方向与程序总效应相反。全量基因、每位供者、两种方法和未可估计行均在交付表中。 [E08,E10]

| 程序 | Krieger，11位可估计供者 | GSE297148，4位供者 |
|---|---|---|
{chr(10).join(gtbl)}

## 能写到什么程度？

可写为：在两个已研究的 PDAC 数据中，部分同一细胞的三种固定程序同时处于供者内相对低位；预测 S 组中这一组合通常更常见。新 PDAC 四位供者的两种方法方向一致；先导数据存在 p100 的方法分歧以及部分条件估计 HOLD。剔除字面共享基因后仍有局部方向支持，但关联幅度和基因排序受程序集合、评分输入和方法影响。 [E03,E07,E08]

该结果是相对预测分组和 RNA 表达程序的探索性关联；本轮没有独立蛋白、功能状态或药物扰动测量，不能据此确认缺氧、凋亡发生、真实药敏或药物特异机制。两个研究分别为单细胞与单核测量，不能把数值差异直接归因于癌种、研究或患者生物学。新结果不改写旧 0/24、0/9 和既有 P/q。 [E01,E11]

数值核对：16/16 个输入按冻结哈希、细胞顺序和计数通过；程序重建最大误差 {max_error:.2g}；93 个可估计供者×方法×程序的逐基因贡献还原原程序 M2，最大误差 {assembly['max_gene_decomposition_error']:.2g}。独立 `lm.fit` 核对248个计划事件行，其中232个条件系数可估计，最大差异 {direct['max_direct_OLS_abs_delta']:.2g}；其余16项按零事件变异规则保留 HOLD。没有计算本轮 P/q 或置信区间。 [E09]
'''
    write(TASK/'结论与证据.md',report)

    captions='''# 图注与阅读说明

## 图1：逐供者三程序相对低位细胞比例

每个面板为一项研究和一种评分方法。点按供者列出原有 M2 共同支持细胞中，三个固定程序分数均严格低于该供者、该方法的合并 S/R 第25百分位的比例；空心圆为预测 R，三角为预测 S，连接线只连接同一供者两组。右侧为同一批细胞上加入测序深度与周期样条后的线性条件系数，以百分点显示；不画推断区间。`SUPPORT HOLD` 为原支持不足，`M2 HOLD: zero events` 为某组低位事件数为0，依据本轮预先冻结的保守规则不报条件系数，后者仍展示原始人数和比例。数据：`results/逐供者共现完整表.csv`；绘图脚本：`scripts/plot_donors.R`。

替代文本：Krieger 和 GSE297148 各有 UCell 与 Beyondcell 面板，大多数供者的 S 组三项低位比例高于 R；Krieger p100 的 UCell 稍低于 R，而 Beyondcell 较高。p003 UCell 原支持不足，另外数项因一组事件数为零而没有条件系数。

## 图2：同一供者的基因子集敏感性

每行是供者，每列依次是完整固定程序、去除11条签名输入、去除三个程序间共享基因、两者都去除。数字为同一原 M2 支持细胞上的三项相对低位 S−R 线性条件系数（百分点）；颜色以0为中心、−30至+30百分点共享尺度。`H` 为原共同支持不足，`Z` 为至少一个组的二元事件零变异。各缩减集合在同一细胞中分别重定第25百分位，不能将差值解释为被删基因的因果作用。数据：`results/逐供者共现完整表.csv`、`results/同供者版本变化汇总.csv`。

替代文本：新 PDAC 四位供者在所有四个基因版本和两种方法下的可估计系数均为正；缩减集合后多数数值变小。Krieger p100 在 UCell 完整版和同时去两类基因的版本中略为负，其余可估计值多为正；灰格明确标出不可估计。

两图为研究交流用临时图；PDF 和 PNG 对应同一底表。图像已由本次 AI 执行者查看渲染；研究者人工核验及投稿尺寸、字体和期刊要求尚未完成。
'''
    write(TASK/'图注与阅读说明.md',captions)

    checks=f'''# 核对记录及局限

- 冻结协议：`{freeze['protocol_sha256']}`；冻结时记录 {freeze['hash_check_files']} 个来源文件，计算前重新核对全部哈希。
- 16位供者输入全部通过；固定程序重算与既有分数最大差异 {max_error:.2g}。未修改或重算旧的药物分数、标签和源数据。
- 32 个供者×方法的原共同支持记录中，31个合格、1个HOLD；93个可估计原程序的基因贡献之和与旧M2的最大差异 {assembly['max_gene_decomposition_error']:.2g}。
- 完整结果：共现256行、8种低位组合2048行、两两相关768行、逐基因贡献17376行、程序分解96行。零事件计数与不可估计分开记录；低位三项同时出现的计数与组合码7一致。
- 用 `lm.fit` 独立复算 {direct['rows']} 个事件行，{direct['eligible_OLS']} 个条件系数数值一致，最大差异 {direct['max_direct_OLS_abs_delta']:.2g}；{direct['conditional_HOLD']} 行按冻结规则零变异 HOLD。无新P/q/CI。
- 首次R执行错误读入1/16行清单并误报完成：见 `checks/partial_roster_read_issue.json`、`logs/analyze_donors_20261113.txt` 和保留但不纳入交付的 `results/per_unit/`。修复为 ASCII ID 清单、16位断言及每单位输出行数和哈希校验，最终结果只来自 `results/per_unit_validated/`。
- 图1和图2已由本次 AI 执行者查看渲染，研究者人工核验待完成。数值验收不代表科学确认；须由研究者审核解释和文章措辞。
- 旧0/24、0/9及原科学release不因本次分析改判；未改原始数据、旧输出、生产数据、飞书或其他会话。实际范围仅两套既有PDAC、固定奥沙利铂签名和三程序。
'''
    write(TASK/'核对记录及局限.md',checks)

    evidence=[
      ['E01','protocol.json; 方案.md','冻结方案、分位线、模型和范围'],
      ['E02','results/供者共同支持与不可比较表.csv','dataset_id, unit_id, method, original status, support and HOLD reason'],
      ['E03','results/逐供者共现完整表.csv','study/method/variant/event；细胞数、比例、M2、越界比例'],
      ['E04','results/研究内供者等权共现汇总.csv','study/method/fixed_full/joint_low；供者均值、范围及方向'],
      ['E05','results/程序两两相关完整表.csv; results/同组共现与边际乘积描述.csv','同组未调整ρ、逐供者正负和算术参照'],
      ['E06','results/固定集合重叠汇总.csv; results/固定基因集逐基因重叠表.csv','固定基因、程序及签名输入完整交集'],
      ['E07','results/同供者版本变化汇总.csv; results/同供者四个基因版本共低并排表.csv','相同供者完整与缩减集合配对'],
      ['E08','results/逐供者逐基因贡献完整表.csv; results/研究内固定基因贡献分类汇总.csv','按供者/方法/程序的全部基因及贡献分类'],
      ['E09','checks/assembly_audit.json; checks/event_direct_lm_audit.json; checks/selected_gene_preparation.json','输入重建、直接lm.fit复核、完整性/模型局限'],
      ['E10','results/研究内固定基因贡献排序_全量.csv','UCell按供者平均有符号贡献绝对值排序；两研究分别'],
      ['E11','../cross_cancer_state_refinement_20261110/consistency_manifest.json; ../../current_repair_release.json','旧0/24、0/9和现有科学release']]
    pd.DataFrame(evidence,columns=['evidence_id','actual_file','row_or_field']).assign(machine_checked='yes',human_verification='pending').to_csv(TASK/'结论—证据对应表.csv',index=False,encoding='utf-8-sig')

    skill_paths=[('experimental-design','1.5','冻结研究单位、对照和决策规则'),('statistical-analysis','2.0','供者级描述、线性模型和不确定性解释'),('anndata','1.4','核对稀疏计数/轴的输入前提；实际读取沿用SciPy二进制路径'),('scientific-visualization','1.4','绘图、缺失与视觉核查'),('scientific-writing','2.3','结论、证据映射和图注')]
    skillrows=[]
    for name,version,use in skill_paths:
        path=PROJECT/'.agents'/'skills'/name/'SKILL.md';skillrows.append(f'| {name} | {version} | `{path}` | `{sha(path)}` | {use} |')
    skills='''# 实际技能与验收记录

本轮在本任务目录作本地记录，不冒用旧白名单会话身份。已实际读取项目技能；未因技能更换评分、分组、原模型或环境。`anndata` 用于稀疏数据前提核对，本轮实际读取既有二进制计数使用 SciPy，未调用 anndata API。

| 技能 | 版本 | 路径 | SHA-256 | 用途 |
|---|---|---|---|---|
'''+chr(10).join(skillrows)+'''

验收分层：输入与实现数值通过；完整结果和 HOLD 已交付；科学解释仍为探索性、描述性，需研究者核验，不代表确认性药效验证。图表经本次 AI 执行者查看渲染，研究者人工核验及目标期刊、投稿格式尚未完成。

技能程序来源：Kassis T, Agarwal V, He Y, Patel D, Brueckner AM. *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. arXiv:2609.00065, 2026. https://doi.org/10.48550/arXiv.2609.00065。该引文说明技能来源，不是本项目生物学证据；2026-11-13 已查看 arXiv 当前记录。
'''
    write(TASK/'实际技能与验收记录.md',skills)

    readme='''# PDAC 奥沙利铂三程序同细胞共现

从 [结论与证据](结论与证据.md) 开始；先前冻结定义见 [方案](方案.md) 和 `protocol.json`。

- 逐供者人数、比例、条件结果及全部 HOLD：`results/逐供者共现完整表.csv`；原共同支持和原因：`results/供者共同支持与不可比较表.csv`。
- 三程序8种低/非低组合、两两相关及分位线：`results/三程序低位八种组合完整表.csv`、`results/程序两两相关完整表.csv`、`results/逐供者分位线与边界表.csv`。
- 共享基因与签名输入完整名单：`results/固定基因集逐基因重叠表.csv`、`results/固定集合重叠汇总.csv`。
- 全部逐供者/方法/程序/基因贡献：`results/逐供者逐基因贡献完整表.csv`；供者和研究内分类/排序表、同供者敏感性配对表均在 `results/`。
- 图1、图2见 `figures/`，图注和替代文本见 [图注与阅读说明](图注与阅读说明.md)。
- 数值与错误恢复见 [核对记录及局限](核对记录及局限.md)，来源和结论对应见 `结论—证据对应表.csv`，完整冻结输入哈希见 `inputs/frozen_input_manifest.csv`。

这是供者级描述性结果，S/R是相对预测标签；不作为实测药敏、药物特异性或机制验证。Krieger细胞与GSE297148细胞核分开报告。
'''
    write(TASK/'README.md',readme)

    commands='''# 实际运行入口

所有命令从本任务目录运行。`freeze_protocol.py` 已执行并拒绝覆盖已有冻结协议；以下后续命令沿用原协议及源哈希，分析脚本按供者生成带哈希的检查点。

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
& 'F:\\课题\\类器官数据\\NEW\\runtime\\cadrres\\venv\\Scripts\\python.exe' -X utf8 .\\scripts\\prepare_selected_genes.py
& 'D:\\Env\\R-4.4.0\\bin\\Rscript.exe' --vanilla .\\scripts\\analyze_donors.R
& 'D:\\Env\\R-4.4.0\\bin\\Rscript.exe' --vanilla .\\scripts\\audit_event_ols.R
& 'F:\\课题\\类器官数据\\NEW\\runtime\\cadrres\\venv\\Scripts\\python.exe' -X utf8 .\\scripts\\assemble_results.py
& 'D:\\Env\\R-4.4.0\\bin\\Rscript.exe' --vanilla .\\scripts\\plot_donors.R
& 'F:\\课题\\类器官数据\\NEW\\runtime\\cadrres\\venv\\Scripts\\python.exe' -X utf8 .\\scripts\\report_and_finalize.py
& 'F:\\课题\\类器官数据\\NEW\\runtime\\cadrres\\venv\\Scripts\\python.exe' -X utf8 .\\scripts\\verify_final.py
```

实际日志在 `logs/`。初次R读取供者清单时的中文路径编码截断及其隔离记录保留在 `checks/partial_roster_read_issue.json`；不要把 `results/per_unit/` 当最终结果。
'''
    write(TASK/'复跑命令.md',commands)

    audit_sources=[TASK/'protocol.json',TASK/'方案.md',TASK/'checks/freeze_receipt.json',TASK/'inputs/frozen_input_manifest.csv',TASK/'inputs/frozen_units.csv',TASK/'checks/assembly_audit.json',TASK/'checks/event_direct_lm_audit.json',TASK/'checks/partial_roster_read_issue.json']
    outputs=[p for p in RESULTS.iterdir() if p.is_file()]+[p for p in (TASK/'figures').iterdir() if p.is_file()]+[TASK/n for n in ['README.md','结论与证据.md','图注与阅读说明.md','核对记录及局限.md','结论—证据对应表.csv','实际技能与验收记录.md','复跑命令.md']]
    scriptfiles=sorted((TASK/'scripts').glob('*'))+[TASK/'freeze_protocol.py']
    manifest={'created_utc':datetime.now(timezone.utc).isoformat(),'protocol_sha256':freeze['protocol_sha256'],'scope':'two existing PDAC studies, oxaliplatin fixed signature, three noncycle programs, donor descriptive','data_or_release_modified':False,'new_P_q_CI':False,'human_scientific_review':'pending','output_files':[{'path':str(p.relative_to(TASK)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(outputs)],'source_and_check_files':[{'path':str(p.relative_to(TASK)).replace('\\','/'),'sha256':sha(p)} for p in audit_sources],'scripts':[{'path':str(p.relative_to(TASK)).replace('\\','/'),'sha256':sha(p)} for p in scriptfiles if p.is_file()],'all_frozen_input_hashes':'inputs/frozen_input_manifest.csv','per_unit_checkpoints':'results/per_unit_validated/*_receipt.json','failed_partial_run':'results/per_unit/; excluded'}
    (TASK/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    activity=TASK/'activity_log.jsonl'
    event_record={'event_id':'pdac_cooccurrence_20261113_complete','utc':datetime.now(timezone.utc).isoformat(),'phase':'limited cooccurrence and fixed-gene contribution','skills':[{'path':str(PROJECT/'.agents/skills'/n/'SKILL.md'),'version':v,'sha256':sha(PROJECT/'.agents/skills'/n/'SKILL.md'),'use':use} for n,v,use in skill_paths],'inputs':['protocol.json','inputs/frozen_input_manifest.csv','previous M2 support and fixed labels'],'outputs':['结论与证据.md','results/逐供者共现完整表.csv','results/逐供者逐基因贡献完整表.csv','figures/Fig1_donor_joint_low.pdf','figures/Fig2_subset_sensitivity.pdf'],'acceptance':{'numeric':'PASS: 16/16 input alignment; 93 eligible gene decompositions and 248 event audits','interpretation':'descriptive only; human review pending; no new p/q/CI'},'limitations':['same RNA scoring and expression','4 independent new donors','M2 linear predictions can fall outside probability bounds','PDAC malignant identity not approved'],'external_messages':'none'}
    lines=[x for x in activity.read_text(encoding='utf-8').splitlines() if x.strip() and json.loads(x).get('event_id')!=event_record['event_id']]
    lines.append(json.dumps(event_record,ensure_ascii=False))
    activity.write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('REPORT_COMPLETE',len(outputs),'outputs; protocol',freeze['protocol_sha256'],flush=True)


if __name__=='__main__':main()
