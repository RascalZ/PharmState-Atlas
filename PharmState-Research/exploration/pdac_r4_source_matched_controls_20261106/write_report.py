from common import *
d=json.loads((R/'decision.json').read_text());checks=json.loads((R/'final_checks.json').read_text());assert d['decision']!='GO','GO requires independent PDAC qualification/replication before final report'
tails=pd.read_csv(R/'tables/primary_empirical_comparisons.csv');ps=pd.read_csv(R/'tables/real_PDO_target_summary.csv');loo=pd.read_csv(R/'tables/real_actual_LOO_summary.csv');le=pd.read_csv(R/'tables/real_leading_edge_support_summary.csv');gene=pd.read_csv(R/'tables/real_leading_edge_gene_overview.csv');rho=pd.read_csv(R/'tables/all_source_gene_effect_correlations.csv');paths=pd.read_csv(R/'tables/all_primary_target_pathways.csv');end=json.loads((R/'full_execution.json').read_text());start=json.loads((R/'execution_start.json').read_text());elapsed=(datetime.datetime.fromisoformat(end['utc']).timestamp()-start['epoch'])/3600
realpaths=paths[paths.family.eq('real')]
weak=pd.read_csv(R/'runs/real__CTRP__bcs/target_PDO_effects.csv');weak=weak[weak['mode'].eq('remove_input_union')&weak.pathway.eq('HALLMARK_E2F_TARGETS')].sort_values('pdo_id')
weakpositive='、'.join(weak.loc[weak.mean_gene_logCPM_S_minus_R>0,'pdo_id']);weaknegative='、'.join(weak.loc[weak.mean_gene_logCPM_S_minus_R<0,'pdo_id'])
def short(s):return str(s).replace('HALLMARK_','').replace('ucell_signed','UCell').replace('bcs','Beyondcell').replace('remove_input_union','移除输入').replace('full','完整背景')
tt=['| 匹配对照 | 达到或超过真实值 | 加一尾部量 | 95% 蒙特卡洛区间（实际超越频率） | Holm（两比较） |','|---|---:|---:|---:|---:|']
for a in tails.itertuples():tt.append(f"| {'表达/检出匹配' if a.family=='expression_matched' else '再匹配周期相关性'} | {a.n_observed_at_least_real}/{a.B}（缺失 {a.n_missing}） | {a.empirical_tail_plus_one:.3f} | {a.MC95_lower_observed:.3f}–{a.MC95_upper_observed:.3f} | {a.Holm_two_comparisons:.3f} |")
pt=['| 来源 / 方法 | 背景 / 通路 | 正向 PDO | 等权平均差及 bootstrap 95%区间 | 实际留一 NES 范围 |','|---|---|---:|---:|---:|']
for a in ps.itertuples():
    z=loo[(loo.study==a.study)&(loo.method==a.method)&(loo['mode']==a.mode)&(loo.pathway==a.pathway)].iloc[0]
    pt.append(f'| {a.study} / {short(a.method)} | {short(a.mode)} / {short(a.pathway)} | {a.n_positive}/12 | {a.mean_effect:.3f} [{a.bootstrap95_low:.3f}, {a.bootstrap95_high:.3f}] | {z.min_NES:.3f}–{z.max_NES:.3f} |')
shared=gene[(gene['mode']=='remove_input_union')&(gene.n_distinct_views==4)].sort_values('gene');sharednames='、'.join(shared.gene.tolist()) if len(shared) else '无'
realrho=rho[rho.family.eq('real')];rhotext='；'.join(f"{a.method} / {a.mode}: {a.rho_logFC:.3f}" for a in realrho.itertuples())
if d['decision']=='NO_GO':
    main='本轮判定 **NO-GO：不建议把第二条包装成独立的药物特异性生物学发现**。保留为细胞状态关联及方法边界，与第一条合并或置于补充。'
    nextstep='最少只需把三层证据与匹配对照图纳入 R4 的表述：细胞/基因排序跨来源不稳，周期关联部分保留，但其额外性与一致性不足以支撑第二条独立药物发现。无需继续挑基因、换通路或追加独立 PDAC 以追求阳性；本次未启动独立 PDAC、GBM 或实测药敏拟合。'
else:
    main='本轮判定 **不确定（UNCERTAIN）**。现有证据不满足独立复现的 GO 条件，也不能仅凭不显著把信号判为无效；目前不建议单列为已确立的第二条药物生物学发现。'
    nextstep='本轮先收束为方法边界/不确定的状态关联，纳入 R4 的文字和补充图表即可，不再追加分析。若今后仍要主张独立的药物特异性发现，需要另立预定方案，获得同时满足额外性和供者稳定性的证据，不能在当前数据里换基因、通路或阈值。按既定条件，本次不启动独立 PDAC；没有把不显著直接等同于失败。'
reasons=[]
if d['ordinary_cycle_matched_common']:reasons.append('周期相关性也匹配后的普通基因组合，达到真实关联强度的频率区间下限仍大于 5%，满足冻结的 NO-GO 条件。')
if d['real_direction_reversal_observed']:reasons.append('实际留一分析或多数 PDO 的固定通路效应出现方向逆转，满足冻结的方向稳定性 NO-GO 条件；具体组合见下表及完整留一记录。')
if not d['real_PDO_LOO_gate']:reasons.append(f"供者一致性/留一门槛未全部通过：最弱组合仅 {d['minimum_real_n_positive']}/12 PDO 同向，预设要求每个组合至少 9/12，且所有实际留一目标 NES 为正。未通过 GO 门槛本身不自动等于 NO-GO。")
report=f'''# R4 第二条关联：匹配对照执行报告

{main}

分析对象仍是**相对预测 S/R 分组的表达关联**。这里没有真实敏感/耐药标签验证，通路方向不代表药效或因果机制；既有实测药敏验证结论和 release 门禁没有因此改变。

## 已完成的证据

使用 Krieger2021 PDAC 的 12 位供者/12 个 PDO、46,693 个既有 QC 细胞。紫杉醇的 CTRP 与 PRISM 签名分别用 UCell signed、Beyondcell 评分。两类匹配随机对照各 199 对，共 398 对；完成 {d['n_complete_runs']}/{d['n_expected_full_contrasts']+d['n_expected_LOO']} 个比较，包括 48 次真实签名留一 PDO 重拟合。全部 {d['n_all_pathway_rows']:,} 条通路记录和逐基因结果均保留；未只保留显著项。

| 层面 | 确定的结论 | 不能据此声称什么 |
|---|---|---|
| 细胞排序/分组 | 换来源后的 PDO 内相关中位数：UCell 0.0165、Beyondcell −0.1297；预测 S 组 Jaccard 中位数分别 0.1432、0.1007 | 同一批细胞稳定预测为真实敏感或耐药 |
| 基因效应 | 跨来源整体 logFC 模式一致性低；逐基因逐 PDO 支撑和输入重叠均已补全 | 相同药物跨来源复现了同一套基因机制 |
| 通路关联 | 旧的 16 个 E2F/G2M 合并 NES 完全重现；新 BH 范围下 {int(realpaths.new_pair_universe_FDR.lt(.05).sum())}/16 项 <0.05；但各 PDO、方法和来源的强弱不同 | 合并显著等于每个 PDO 各自复现，或移除输入后就证明药物特异性 |

全基因效应跨来源 Spearman：{rhotext}。完整比较见 [基因模式相关](tables/all_source_gene_effect_correlations.csv)。

旧汇总中 Beyondcell 的 −0.0901 是 PRISM/Beyondcell 对主模型 CTRP/UCell 的相关；本轮 −0.4583 是固定 Beyondcell 后比较 CTRP 与 PRISM，比较对象不同。旧表的两个相关数值均已精确重现，见[参照定义核对](gene_reference_reconciliation.json)，没有重拟合或替换旧结果。

E2F/G2M 各 200 个基因，原始共享 73 个；16 个比较均来自同一批 12 个 PDO，因此是相关的诊断视角，不是 16 次独立复现。

## 匹配对照和 go/no-go

真实主指标是全部 16 个预定有符号 NES 的最小值：**{d['primary_real_T']:.6f}**。两个来源、两个方法、两条通路和两种基因背景全部进入指标，未挑最强结果。随机对照重新走评分 → PDO 内分组 → 原始 UMI 汇总 → 配对 edgeR → 全部 50 条 Hallmark 的完整流程。

{chr(10).join(tt)}

上表区间描述随机签名抽样的蒙特卡洛精度，不是患者效应区间；加一尾部量是匹配参照诊断，不能当作严格随机药物实验的因果 P 值。匹配保留正负臂和跨来源重叠结构、表达/检出特征；增强对照再匹配周期相关性，但没有匹配全部基因协方差或所有细胞状态。周期匹配也可能匹配到真正药物相关的周期成分，因此结论是“未显示超出该周期参照的额外性”，不能证明完全不存在药物生物学或周期因果作用。

两类参照和全部点见[匹配对照图](figures/01_matched_reference.png)；逐PDO、实际留一和细胞排序图及阅读说明见[图注](figures/图注.md)。

{' '.join(reasons)}

GO 原规则要求两类尾部量均 ≤0.025、各自蒙特卡洛区间上限 <0.025，并通过全部 PDO/留一稳定性条件。NO-GO 与不确定分别按冻结规则判断，没有因为“结果不显著”就强行判失败。[机器可读判定](decision.json)和[冻结方案](方案.md)保留所有条件。

## 哪些 PDO、哪些基因支撑信号

下表使用固定完整通路基因集的逐 PDO 平均 logCPM(S−R)，等 PDO 权重 bootstrap 10,000 次；它不是单 PDO 富集检验，也不是 edgeR logFC 的区间。

{chr(10).join(pt)}

最弱的 CTRP/Beyondcell/移除输入/E2F 组合，正向 PDO 为 {weakpositive}；负向 PDO 为 {weaknegative}。这是点估计符号，不是逐 PDO 显著性判断，其中 p018、p022、p047、p032 的差值接近零。9/12 是本次预先固定的操作性稳健门槛，不是普适医学或统计标准。这与选中的 leading-edge 大多同向并不矛盾：前者使用固定完整通路基因，后者经过同一合并结果的选择。逐 PDO 原始效应值全部保留，不能只展示支持较好的 PDO。

leading-edge 基因是合并富集后选出的，只作贡献描述。所有这些基因在 12 个 PDO 两组中的检出、效应方向和实际数值均保存在[逐基因逐 PDO 表](tables/real_leading_edge_gene_PDO_support.csv.gz)；[各 PDO 对选中基因的贡献](tables/real_selected_leading_edge_PDO_contributions.csv)与[完整留一结果](tables/real_actual_LOO_targets.csv)分开保存。

去掉 p019 后，CTRP/Beyondcell/移除输入的 E2F 有一次 NES 点估计翻负（−0.971，P=0.512，单视角 BH=0.581）。这足以让原先“所有留一 NES 为正”的 GO 条件不过，但不构成可信的相反机制。本轮不以该孤立、非显著翻向单独触发“明确反转”的 NO-GO 分支。汇总脚本草稿曾把任意负 NES 直接视为明确反转；审查后纠正这一过宽解释，保留原草稿与[审查记录](direction_reversal_review.json)。主指标、随机次数、匹配参照阈值和 GO 规则均未改变。

移除全部对应评分输入后，仍出现在四种来源/方法视角中的 leading-edge 基因共 {len(shared)} 个：{sharednames}。这份完整交集只用于说明信号组成，不能把它再包装成独立发现或新的药物签名。输入重叠的完整统计见[支撑汇总](tables/real_leading_edge_support_summary.csv)。

## 最少的下一步

{nextstep}

## 执行与局限

- 数值/交付检查：{checks['numerical_and_delivery_checks']}；科学判定：{d['decision']}。两者不是同一件事。
- 全部数值、完整性、输入/代码哈希、时间和磁盘检查通过；整机可用内存预留线有3/875次快照低于0.5 GiB，最低0.327 GiB。该资源偏差保留为未通过项并已审查，不能称“所有检查全通过”。没有缺失比较或数值错误，完整输出用于当前诊断；原因及连续峰值不能从这些快照确定。见[资源偏差审查](resource_exception_review.json)。
- 所有 PDO 的官方 UCell 校验和真实签名分组一致性检查通过；真实原始计数与旧汇总一致；旧 16 个 NES 最大差为 {d['max_existing_NES_difference']:.3g}。这证明实现可比，不证明药物预测已获验证。
- 原资源估计不足，经用户明确同意将总上限从 4 小时延至 10 小时；最多两个 R 进程及 20 GiB 磁盘预算不变。本轮至推断完成耗时 {elapsed:.2f} 小时。[授权及代码核查](resource_extension.json)完整保留。
- 两次匹配改进发生在任何随机评分/差异/通路结果产生前，依据是预定的匹配平衡标准。已归档旧版本；未调整随机次数、科学终点或判定阈值。
- 同一数据用于分组和表达关联，移除输入不能消除共表达/选择依赖；leading-edge 仍是事后选择。周期相关匹配中的恒定表达中性编码、缺失符号及未匹配因素详见[实现说明](implementation_notes.md)。
- 当前分支不在监督白名单，按既有“不自动扩展”规则记录本地 [activity_log.jsonl](activity_log.jsonl)，没有冒用其他会话身份、跨会话控制或发送飞书。原始数据、旧结果、生产库和 release 门禁不改。

技能使用及软件来源：项目 `statistical-analysis`、`get-available-resources`、`pathway-enrichment`、`scientific-visualization`；宿主 NGS 差异分析技能仅用于输入/设计核查，沿用既有 edgeR/fgsea。已加入软件引用：Kassis T, Agarwal V, He Y, Patel D, Brueckner AM (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*, [doi:10.48550/arXiv.2609.00065](https://doi.org/10.48550/arXiv.2609.00065)。此项是工具来源，不是生物学证据。
'''
(R/'报告.md').write_text(report,encoding='utf-8')
readme='''# R4 第二条关联后续：交付入口

先读 [报告.md](报告.md)，再看 [方案.md](方案.md)、[decision.json](decision.json) 和 [final_checks.json](final_checks.json)。所有新分析产物均在本目录；原始/历史来源只读。

## 文件导航

- `evidence/`：原有三层证据及原有缺口，含全部16目标富集与基因/PDO支撑。
- `protocol.json` / `protocol_freeze.json`：v1.2科学方案及不可变哈希；`resource_extension.json`：用户批准的10小时资源补充。
- `assets/`：冻结的原始签名、398对控制签名、逐基因匹配映射、匹配特征、GMT和PDO元数据。
- `scores/`：12个PDO的所有分数/标签压缩数组与分组统计。标签0=缺失、1=中间、2=边界、3=预测R、4=预测S、5=不可分组；细胞顺序对应输入缓存，签名顺序见 `control_signatures.json`，分组数组行顺序见 `contrast_catalog.csv`。
- `pseudobulk/`：原始UMI汇总，little-endian int32、32738基因×24列、Fortran列顺序。基因见 `assets/genes.txt`，列为PDO元数据顺序，每PDO依次预测R/S。不得当作归一化表达。
- `runs/`：1596个完整比较及48个实际留一比较；每个含全部基因结果、过滤基因、样本QC、两背景全部通路、覆盖、目标逐PDO效应及回执。
- `tables/`：全量合并表、主指标分布、PDO/留一、基因贡献、匹配和验收检查；没有只留下显著行。
- `figures/`：PNG/PDF及来源记录。图01匹配参照，图02逐PDO效应，图03实际留一，图04细胞排序；图00是完整校验批次QC。
- `logs/`：R日志、版本和资源快照；`activity_log.jsonl` 是本分支实际技能及验收记录。
- `delivery_manifest.json`：交付文件大小和SHA256；大矩阵保留，不重复上传。

## 复跑

为避免覆盖，不在已经完成的目录重做生成或重置计时。将脚本、冻结的 `assets/`、`evidence/`、`protocol.json`、`protocol_freeze.json`、`resource_extension.json`、`direction_reversal_review.json`、`contrast_catalog.csv`、`input_manifest.json`、`control_generation.json` 和 `control_structure_audit.json` 复制到同一 `exploration/` 下新的空任务目录，再使用现有环境。保留相同相对层级以读取已核准缓存。方向审查记录仅适用于完全相同输入和算法的复现；新数据/新方法须重新审查，不能复制旧结论。只要方法/输入或代码改变，须作为新的版本，不伪装成续跑。

PowerShell 顺序（工作目录为新任务目录；Python/R都使用引号包围的绝对路径）：

```powershell
$taskPython = 'F:\\课题\\类器官数据\\NEW\\runtime\\cadrres\\venv\\Scripts\\python.exe'
$taskR = 'D:\\Env\\R-4.4.0\\bin\\Rscript.exe'
$env:OMP_NUM_THREADS='1'
$env:OPENBLAS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
foreach ($stageDir in @('cache','scores','pseudobulk','runs','tables','logs','figures')) {
    New-Item -ItemType Directory -Path (Join-Path (Get-Location) $stageDir) -Force | Out-Null
}
& $taskPython (Join-Path (Get-Location) 'audit_controls.py')
& $taskPython (Join-Path (Get-Location) 'score_and_group.py')
& $taskPython (Join-Path (Get-Location) 'run_stage.py') calibration
& $taskR (Join-Path (Get-Location) 'calibration_QC.R')
& $taskPython (Join-Path (Get-Location) 'run_stage.py') full
& $taskPython (Join-Path (Get-Location) 'score_secondary_summary.py')
& $taskPython (Join-Path (Get-Location) 'summarize_results.py')
& $taskPython (Join-Path (Get-Location) 'gene_evidence.py')
& $taskR (Join-Path (Get-Location) 'make_figures.R')
```

当前交付的原始生成脚本和 v1/v1.1 档案仅用于追溯评分前的匹配改进，不要在本目录重新抽取基因或覆盖冻结资产。生成种子为2026110601；bootstrap为2026110602；fgsea每次重置20261105。官方UCell2.8.0、edgeR4.2.2、fgsea1.30.0均保持现有安装环境，未升级或训练模型。
'''
(R/'README.md').write_text(readme,encoding='utf-8')
checklines=['# 检查记录','',f"计算及交付检查：{checks['numerical_and_delivery_checks']}；科学解释：{d['decision']}。计算通过不代表药敏方法验证通过。",'', '| 检查项 | 结果 |','|---|---|']
checklines.extend(f"| {a['check']} | {'通过' if a['passed'] else ('未通过，资源偏差已审查并保留' if a['check']=='observed_host_memory_above_reserve' else '需审查')} |" for a in checks['checks'])
checklines.extend(['','逐项数值、未通过项及输入哈希见 `final_checks.json`、`tables/final_checks.csv`。来源文件最终复核与运行开始时清单比较；未覆盖原始数据或 release。','', '特别记录：UCell 缓存接口校验修正、评分前匹配改进、经用户批准的10小时预算、非显著NES翻向不强判反向，均有独立记录和原版本档案。全部负结果、缺失/未检验状态均保留。','', '监督记录：本分支未进入项目白名单，因此记录本地实际技能和验收，不冒用其他会话身份调用监督CLI、不自行登记或发送外部通知。'])
(R/'检查记录.md').write_text('\n'.join(checklines)+'\n',encoding='utf-8')
event('report','completed',['statistical-analysis','scientific-visualization'],['decision.json','final_checks.json','tables/','figures/'],['报告.md','README.md'],'Plain-language interpretation separates cell order, gene effects and pathway association; full negative/uncertain results retained. Software skill citation included; no manuscript or release edited.')
print('REPORT_WRITTEN',d['decision'],flush=True)
