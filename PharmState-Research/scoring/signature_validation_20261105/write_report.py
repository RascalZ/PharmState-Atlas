from pathlib import Path
import sys,json,hashlib,datetime,csv
R=Path(__file__).resolve().parent;P=R.parents[2];DEP=P/'PharmState-Research/expression/GSE217956'
sys.path.insert(0,str(DEP/'.validation_deps'));sys.path.insert(0,str(DEP/'.scipy_compat'))
import pandas as pd,numpy as np
decision=json.loads((R/'decision.json').read_text(encoding='utf-8'));alg=json.loads((R/'algorithm_crosscheck.json').read_text(encoding='utf-8'))
g=pd.read_csv(R/'global_validation.csv');c=pd.read_csv(R/'correlations_primary_signatures.csv');s=pd.read_csv(R/'PDO_signature_scores.csv');source=pd.read_csv(R/'correlations_all_sources.csv')
technical=pd.read_csv(R/'technical_partial_correlations.csv');stable=pd.read_csv(R/'cell_number_rank_stability.csv');loo=pd.read_csv(R/'leave_one_PDO_out.csv');within=pd.read_csv(R/'within_PDO_technical_correlations.csv')
methods={'ucell_signed':'UCell 分臂后带符号差值','bcs':'Beyondcell 计分公式'}
drugs=['5-fu','erlotinib','gemcitabine','irinotecan','oxaliplatin','paclitaxel']
def f(x):return f'{float(x):.3f}'
def interval(x):return f"{f(x.ci95_low)} 至 {f(x.ci95_high)}"
lines=['# 全部 12 个 PDAC PDO、六药签名评分验证','',f'完成时间：{datetime.datetime.now(datetime.timezone.utc).isoformat()}。协议在本次评分前冻结，SHA-256 见 `protocol_freeze.json`。没有迁移、重训练或结果驱动的签名选择。','']
supported=decision['status'].startswith('SUPPORTS')
lines+=['**结论：'+('满足本次预设的有限推进条件，可讨论进入 R3；仍不代表临床药敏分类已获验证。' if supported else '本次未满足预设的药效预测推进条件；不能据此将该路线作为已经验证的药敏预测主线推广到其余四套数据。')+'**','', '技术运行完成与药效证据是两件事。这里检验的是固定签名及规则在这 12 个 PDO 上能否正确排列同药反应强弱；没有拟合敏感/耐药阈值，没有输出 IC50 或有效概率。非显著或不确定不证明所有签名方法都无效。','', '## 1. 实际完成范围','', '- 12 个既有 PDO/供体键，46,693 个原 QC 通过细胞，32,738 个原始基因；未按原六位/新增六位拆组。','- 6 个已测药名、11 条来源特定的 SSc 签名。CTRP > GDSC > PRISM 的来源顺序事先固定，主要检验使用六条签名，全部 11 条均报告。','- 两种计分：官方 UCell 2.8.0 分别评分 up/down 后相减；固定作者 Beyondcell 公式复现。singscore、RNAactDrug 及其他四套数据未启动，本轮范围没有随结果扩张。','- 主要实测终点沿用原项目：72 小时增殖抑制 AUC（越高抑制越强）；次要终点为死亡 AUC（越高死亡效应越强）。保留负值；未将右删失 LD50 下界作为精确浓度做相关。','- 本次签名评分没有接触药敏结果文件；统计阶段才按 PDO/药物键连接。但这套数据和其他模型的既有结果此前已看过，因此是事先约定本轮规则的回顾性验证，不声称全新的盲法确认性外部验证。','', '## 2. 六药整体检验','', '每种药先在 12 个 PDO 间算 Spearman 相关，再对六药的相关系数等权平均。置换以完整 PDO 的六药结果向量为单位，保持药物间依赖；99,999 次置换，20,000 次配对 PDO bootstrap。下表全局 P 为预设正关联方向的单侧 P；次要方法和终点用于补充，不选择最有利者作为主要结果。','', '| 终点 | 方法 | 六药平均 rho | 95% bootstrap CI | 全局单侧 P | 正方向药物数 |','|---|---|---:|---|---:|---:|']
for row in g.itertuples():lines.append(f'| {"增殖抑制" if row.endpoint=="proliferation_inhibition_AUC" else "细胞死亡"} | {methods[row.method]} | {f(row.mean_spearman_rho)} | {interval(row)} | {row.permutation_p_one_sided:.5f} | {row.n_positive_drug_rho}/6 |')
secondary=g[(g.method=='bcs')&(g.endpoint=='death_AUC')].iloc[0]
lines+=['',f'次要终点中，Beyondcell 对细胞死亡的平均 rho 为 {f(secondary.mean_spearman_rho)}，未作全局多项校正的探索性单侧 P={secondary.permutation_p_one_sided:.5f}，但 bootstrap 95% CI 为 {interval(secondary)}。这项信号完整保留，不能替换预定主要终点或作为方法全面有效的结论。置换检验与百分位 bootstrap 区间不是互为对偶的同一种推断，小样本下判据可能不同；本次按预先约定的主要终点和综合推进规则判断。']
lines+=['','## 3. 主要终点逐药结果','','以下均是固定主要来源、n=12 PDO。P 已按每个方法的六药做 Holm 校正；两方法共 12 项校正、所有来源 22 项校正均另表提供。','', '| 药物 | UCell rho [95% CI] | Holm P（六药） | Beyondcell rho [95% CI] | Holm P（六药） |','|---|---|---:|---|---:|']
for drug in drugs:
    a=c[(c.endpoint=='proliferation_inhibition_AUC')&(c.drug==drug)]
    u=a[a.method=='ucell_signed'].iloc[0];b=a[a.method=='bcs'].iloc[0]
    lines.append(f'| {drug} | {f(u.spearman_rho)} [{interval(u)}] | {u.holm_primary_method6:.5f} | {f(b.spearman_rho)} [{interval(b)}] | {b.holm_primary_method6:.5f} |')
lines+=['','## 4. 输入、算法与技术稳健性','',f'- 132 个 PDO×签名组合（12×11）均已输出两种分数。主要六条签名的细胞可评分比例为 {s[s.primary_signature].eligible_fraction.min():.1%} 至 {s[s.primary_signature].eligible_fraction.max():.1%}；全部来源最低为 {s.eligible_fraction.min():.1%}。','- 单细胞可评分门槛为原签名 500 个基因中至少 50 个被检测到，两方法使用相同细胞集合；每个 PDO/签名至少 100 个可评分细胞。原始 QC 未修改。这些是技术可评价规则，不是敏感/耐药阈值。','- 原始计数文件 SHA-256 与已冻结输入一致；所有细胞总 UMI、检测基因数以及全基因 raw/CP10k 均值均与既有产物复核。','- UCell 固定 maxRank=1500、平均秩处理并列、完整原始基因背景。缺少的签名基因在调用官方函数前显式排除，未补零；保留两臂和未截零的派生差值。',f'- 36 个固定真实细胞 ×11 签名作数值交叉检查：官方 UCell 两臂与独立秩公式最大绝对误差 {alg["UCell_official_vs_independent_rank_formula_max_abs_error"]:.3g}；Beyondcell 公式与未修改作者 bcScore 最大绝对误差 {alg["Beyondcell_author_bcScore_vs_implementation_max_abs_error"]:.3g}，缺失掩码一致。这个检查证明算式与实现相符，不证明药效预测有效。','- Beyondcell 用 log1p(CP10k) 和未做跨细胞 min–max 的 data 分数，按作者规则四舍五入到两位再汇总。没有使用随队列变化的 0–1 展示分数。未安装 Beyondcell 整包；只在检查时调用其固定作者源码，已记录运行路径。','', '| 方法 | 去掉任一 PDO 后，主要终点六药平均 rho 范围 | 500 细胞 ×10 次的逐药排名稳定性范围 |','|---|---|---|']
for m in methods:
    a=loo[(loo.method==m)&(loo.endpoint=='proliferation_inhibition_AUC')]
    b=stable[(stable.method==m)&stable.primary_signature]
    lines.append(f'| {methods[m]} | {f(a.mean_spearman_rho.min())} 至 {f(a.mean_spearman_rho.max())} | {f(b.rho_to_full.min())} 至 {f(b.rho_to_full.max())} |')
lines+=['','下采样是在已算出的单细胞分数上使用相同抽样细胞重新汇总，检验细胞数变化；它不是对 UMI 测序深度重新下采样，也不增加独立药敏样本数。','', '| 方法 | 分别调整 PDO 中位 UMI 后平均 rho | 分别调整 PDO 中位检测基因数后平均 rho | 分别调整原细胞数后平均 rho |','|---|---:|---:|---:|']
for m in methods:
    a=technical[(technical.method==m)&(technical.endpoint=='proliferation_inhibition_AUC')].groupby('covariate').partial_spearman_rho.mean()
    lines.append(f'| {methods[m]} | {f(a["median_n_counts"])} | {f(a["median_n_genes"])} | {f(a["n_cells"])} |')
lines+=['','这些是小样本的描述性偏秩相关，每次只调整一个技术变量；不证明混杂已被排除，不属于重训练药物模型。患者内单细胞分数与 UMI/基因数的相关另保存在 `within_PDO_technical_correlations.csv`，不把细胞相关的 P 值作为患者层药效证据。','', '## 5. 多来源签名是否一致','', '| 药物 | UCell：不同来源对增殖抑制 AUC 的 rho | Beyondcell：不同来源的 rho |','|---|---|---|']
for drug in drugs:
    a=source[(source.drug==drug)&(source.endpoint=='proliferation_inhibition_AUC')]
    texts=['；'.join(f'{x.study} {f(x.spearman_rho)}' for x in a[a.method==m].itertuples()) for m in methods]
    lines.append(f'| {drug} | {texts[0]} | {texts[1]} |')
lines+=['','多来源结果完整展示；不把某个替代来源的好结果替换为已冻结的主要来源。同一签名换算法并不是独立生物学验证，药筛来源之间也可能共享细胞系。','', '## 6. 预设终点与本轮决策','']
for name,value in decision['checks'].items():lines.append(f'- `{name}`：{"满足" if value else "未满足"}。')
lines+=['',f'机器可读结论：`{decision["status"]}`。','', '这些推进条件是本项目事先固定的操作规则，不是已经发表的临床验证标准。无论本次是否达到，都不修改全项目 release，不自动对其他四套数据或网站全量运行。若未达到，本轮就在此结束；不追加参数试验、换终点、换方向或筛选患者去追求阳性。','', '可以把这里的结果写成 R2 的真实方法验证结果。若药效证据不足，R3 不能默认继承“预测准确”的前提；细胞状态中的签名倾向仍可作为探索，但不应重新包装成已验证药敏预测。','', '## 7. 适用边界','', '- 每个药物只有 12 个 PDO/供体键；72 对药物测量、46,693 个细胞均不等于 72 或数万个独立患者。Bootstrap 区间条件于本次固定分数，不包含签名构建的不确定性。','- 表达与药敏只能核准到同一个 PDO line，具体 passage/aliquot 匹配未知。患者身份沿用既有来源键，未做基因型指纹确认。','- PDO 培养物来源不能证明其中每个细胞均为恶性细胞。未作本次新恶性身份判定，不能从本结果推断克隆级药物杀伤。','- 六药名称匹配附有作者药物身份注释，未把活性代谢物、组合药或盐型静默替换为同一种实验制剂。','- 当前结果仅检验本次冻结的签名及规则。GBM、CRC、HGSC 的跨癌种准确性未被验证，零分和负分没有被标成真实耐药。','', '## 8. 图表、数据和复跑','', '- [两方法逐药相关及区间](figures/drug_correlations.png)；矢量版本 `figures/drug_correlations.pdf`。','- [全部 72 对主要评分与实测数据](figures/primary_scatter.png)；矢量版本 `figures/primary_scatter.pdf`。','- `correlations_primary_signatures.csv`、`global_validation.csv`：主要结果。','- `correlations_all_sources.csv`、`leave_one_PDO_out.csv`、`technical_partial_correlations.csv`、`cell_number_rank_stability.csv`：完整补充结果。','- `inputs/*/cell_scores.csv.gz`：两臂、带符号分数、检测数量及细胞可评分标记；原始输入未改。','- `protocol.json`、`protocol_freeze.json`、`algorithm_crosscheck.json`、`statistical_implementation_checks.json`、`activity_record.json` 和 `delivery_manifest.json`：可追溯记录。','', '在本任务目录，用项目既有 Python 3.12 运行绝对路径 `run_scoring.py`（校验后跳过已完成 PDO）；运行 `D:\\Env\\R-4.4.0\\bin\\Rscript.exe .\\check_author_bcs.R`；再运行 `check_scores.py`、`check_statistics.py`、`analyze_validation.py`；用 Rscript 运行 `plot_validation.R`，最后运行 `write_report.py`。`freeze_protocol.py` 拒绝覆盖已冻结协议。','', '## 9. 主要方法和技能引用','', '- Fustero-Torre et al. Beyondcell. Genome Medicine (2021). https://doi.org/10.1186/s13073-021-01001-x 。签名及代码以冻结 GitHub commit 为准。','- Andreatta & Carmona. UCell. Computational and Structural Biotechnology Journal (2021). https://doi.org/10.1016/j.csbj.2021.06.043 。本次执行版本 2.8.0。','- Krieger et al. PDAC 来源研究 (2021). https://doi.org/10.1038/s41467-021-26059-4 。实验数据沿用已核准补充表 6。','- Kassis T., Agarwal V., He Y., Patel D., Brueckner A. M. Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents (2026). https://doi.org/10.48550/arXiv.2609.00065 。已核对当前 v2 元数据；用于统计与科研图表程序规范，不作为本项目药效证据。','']
(R/'验证报告.md').write_text('\n'.join(lines),encoding='utf-8')
record=json.loads((R/'activity_record.json').read_text(encoding='utf-8'));record.update(recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),phase='complete',scientific_decision=decision['status'],algorithm_checks=alg['status'],scored_cells=46693,scored_PDOs=12,original_release_changed=False,figure_review='See figure_review.json for visual inspection status')
(R/'activity_record.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
with (R/'activity_log.jsonl').open('a',encoding='utf-8') as stream:stream.write(json.dumps(record,ensure_ascii=False)+'\n')
print('REPORT_WRITTEN',decision['status'])
