"""Write navigation, captions and audit narrative for existing first-round outputs."""
from pathlib import Path
import datetime,json
R=Path(__file__).resolve().parent
def link(label,f):return f'[{label}](<{(R/f).as_posix()}>)'
def write(f,s):(R/f).write_text(s.strip()+'\n',encoding='utf-8')
captions='''# 四张图的图注、证据与可访问描述

本轮图为项目审阅图，不声称已满足某期刊版式；每图均有PNG（180 dpi）与矢量PDF。原始数据未作图像修补，图形由冻结结果表直接绘制，代码为 `plot_first_round.R`。没有根据显著性删除药物、程序或来源。建议在PDF原始大小阅读密集供者图。

## 图1　五套数据登记人数与实际分析分母

A：灰色为全部登记条件下的不重复供者数，蓝色为主条件层至少一个单位达到400细胞的供者数；数量达标不代表评分或分组达标。B：六个固定主签名、两方法在主层中最终合格供者数的最小—最大范围；不是置信区间。虚线为本项目沿用的6位供者推断门槛，并非通用统计定理。CRC的0表示无合格分析供者，不表示零关联；其TPM尺度与每组88细胞导致HOLD。区域、时间及培养重复未增加供者分母。

证据：`五套数据分工与资格表.csv`、`tables/eligibility_plot.csv`，字段total_donors、primary_count_eligible_donors、final_main_donors_min/max；主层定义见`metadata/unit_plan.csv`。登记12/10/3/5/4位供者，最终12、5–7、1–3、3、0位。

替代文字：两面板人数图。PDAC保留12位；GBM173从10位登记供者缩至主签名的5–7位；GBM141只有1–3位、HGSC为3位；CRC无合格供者。蓝色范围不代表误差条。

## 图2　四程序、六药的逐供者效应

行依次为PDAC已查看先导、GSE173278初发第一代PDE、GSE141946两周GBO、HGSC初治来源；列依次为周期、间质样、缺氧、凋亡相关表达程序。使用六个固定主签名、UCell有符号评分、共同基因版本。每点为一个供者：先在各培养/来源单位内计算预测S−R，再于同条件层等权平均。黑菱形是供者均值；黑横线是至少6位供者时20,000次供者bootstrap的95%分位数区间。空心点为小样本描述；无区间不表示无不确定性。n为每药实际合格供者，不是细胞数。虚线为零差值；横轴单位为程序平均log1p(CP10k)，不是fold change。相同程序的横轴范围为展示而统一，不据此排序癌种效应强弱。图中区间不跨零不自动表示完整检验族q≤0.05，完整q见证据表。

证据：`tables/donor_effects.csv`的S_minus_R；`tables/evidence_all.csv`的mean_S_minus_R、CI95_low/high、n_eligible_donors。过滤is_main、primary_signature、method=ucell_signed、version=common_raw4。CRC全HOLD，见图1和图4，未作为零值点加入图2。全部Beyondcell、替代来源、去输入及背景层保留在完整证据表。

替代文字：16个分面展示四研究的全部六药。厄洛替尼主签名的周期差值普遍为负，伊立替康和奥沙利铂普遍为正；5-FU在PDAC与其他研究方向不一致。其他程序中存在不同方向和接近零的供者点。GBM141和HGSC仅有少数供者，不绘推断区间。

## 图3　全部方法与签名来源的方向支持

每研究11行签名：星号标六条固定主来源，随后保留五条替代来源；每程序有U（UCell）和B（Beyondcell）两列。每格数字是正向S−R的供者数/实际合格供者数。颜色按(正向人数−负向人数)/合格人数编码：橙色正向更多，蓝色负向更多，白色正负平衡，灰色为HOLD；白色不是缺失，也不表示效应大小为零。方向人数是描述，不是显著性等级。不同来源/方法可能有不同合格人数，不能拿分母变化当同一批患者上的效应增强。本图仅共同基因版本；去输入完整表另存。

证据：`tables/evidence_all.csv`，is_main、version=common_raw4；字段signature_id、primary_signature、n_positive、n_negative、n_eligible_donors。签名身份见`assets/drug_signatures.json`。用颜色之外的具体分子/分母保留方向含义。

替代文字：四个研究面板的方向矩阵。周期列在多种签名下较整齐，其他程序存在方法与来源分歧。吉西他滨GDSC替代来源在GBM173可包含更多供者，但没有取代预定CTRP主来源。紫杉醇周期方向的保留不说明选中的是同一批细胞；具体细胞标签重叠另见标签稳定性表。

## 图4　直接输入重叠与跨研究解释边界

A：四程序原始基因数为327、200、200、161；灰色为四套raw-UMI输入不能共同唯一匹配的基因，橙色为共同版本中与任一11条评分签名重叠的基因，蓝色为去掉所有重叠后保留的164、135、144、116个基因。各段计数的定义不同，橙色不是单一药物的重叠率。B：固定预测标签后，对11签名×2方法×4程序共88组合，比较共同与去输入定义的供者均值符号；柱上顺次标“保留+改变+不可计算”。PDAC86+2+0、GBM173 86+2+0、GBM141 84+4+0、HGSC83+5+0。它不是显著性通过率；包含小样本，不说明效应大小不变。CRC的88项全部不可计算，不加入B的四套raw-UMI柱。C、D列出培养、身份、研究与解释限制。程序移除输入后定义变窄，不能据此宣称已消除表达分组偏倚。

证据：`checks/pre_association_coverage.json`、`assets/proposed_program_gene_sets.json`、`tables/input_removal_sensitivity.csv`、`metadata/培养与独立性来源说明.md`及固定protocol。柱图之外没有进行新统计检验。

替代文字：左上为基因定义和重叠组成，右上为去输入前后的符号保留计数；绝大多数均值符号保留，但少数改变。下方文字说明小样本、培养及恶性身份限制，共同方向不能直接等同于药物特异性或癌种因果效应。

## 渲染检查

四张PNG均由本轮代理打开检查，图2已增大字体并增加底部留白以避免横轴标签与图注挤在一起；PDF采用同一绘图函数。未发现裁切的标题、隐藏的分母或将HOLD补成效应零值。报告审阅者仍需核准科学解释；代理视觉核对不是署名研究者的最终图件批准。
'''
links=['# 图件入口','']
for f in ['Fig1_eligibility_donors','Fig2_donor_effects','Fig3_method_source_sensitivity','Fig4_overlap_comparability']:
    links.append(link(f+' PNG','figures/'+f+'.png')+' · '+link('PDF','figures/'+f+'.pdf')+'\n')
write('图表清单及图注.md',captions+'\n\n'+'\n'.join(links))

readme=['# 跨癌种表达状态首轮交付','',
        '**阶段：首轮完整执行与核对完成；到此停止。原科学release仍为HOLD，不接入生产。**','',
        '先读 '+link('首轮结论与下一步','首轮结论与下一步.md')+'，再看 '+link('四程序主面板完整阅读表','四程序主面板完整阅读表.md')+'。没有合格新候选不等于没有共同表达状态；本轮24项主组合均未达到冻结的完整候选要求。','',
        '|交付|内容|','|---|---|']
entries=[('五套数据分工与资格表.csv','登记/主层/实际供者、单位与细胞；尺度与HOLD'),('protocol.json','结果前冻结的完整计算方案；原文件保留'),('方案.md','方案中文说明及后续真实决定'),('coverage_decision.json','用户同意固定共同清单和受限去输入解释'),('resource_decision.json','本轮上限延至10小时；未扩分析范围'),('interpretation_rules.json','状态关联前冻结的24项候选资格规则'),('评分适配核对.json','三个新增研究数值适配，保留作者退出异常'),('评分与标签来源清单.csv','91单位的旧文件路径/哈希、新输出或HOLD'),('跨研究_药物_状态_证据表.csv','1760行全部条件层×签名×方法×程序×版本'),('图表清单及图注.md','4图PNG/PDF、中文图注、可访问描述'),('结论—证据对应表.csv','每条主要报告结论的原表列、范围与文字哈希'),('来源清单.csv','既有输入、脚本与报告来源哈希'),('核对记录.md','实际验收、技术偏差与限制'),('checks.json','12314项数值/范围/原结果保存断言'),('实际技能与验收.json','只记录实际使用技能，不补造历史调用'),('复跑命令.md','本地环境、脚本与接续方式')]
for f,desc in entries:readme.append('|'+link(f,f)+'|'+desc+'|')
readme+=['','## 完整补充证据','',
         'tables/unit_effects_all_planned.csv保留91单位×176项=16,016行（含HOLD）；tables/donor_effects.csv保留7,216行逐供者效应。tables/all24_observation_qualification.csv保留全部24项；tables/study_pair_direction_matrix.csv保留全部研究对的方向比较，并非癌种差异检验。', '',
         'tables/input_removal_sensitivity.csv、donor_label_stability.csv、donor_technical_background.csv、donor_composition_background.csv分别保存去输入、标签、技术与作者组成背景。presentation摘要文件family_reporting_summary.csv、label_stability_descriptive_summary.csv和technical_descriptive_summary.csv只重排/概括已有值，不增加推断。', '',
         'units/下保留54个计算单位的四程序和逐单位结果；42个新增单位同时保留11条签名评分及完整标签。PDAC评分/标签仅以路径和哈希引用。metadata/保留固定单位计划、原轴、映射与培养来源；assets/保留固定基因清单。', '',
         '主比较仅使用预定主条件层。复发/NACT后/8或24周层可在完整表中查看，不能因结果更整齐升格为主分析。没有评分的单位仍能在计划、资格与HOLD记录中找到。', '',
         '未运行全基因差异、全通路富集、随机对照、留一、训练、生产导入或第二轮；未修改飞书、未向其他会话派发任务。旧PDAC结果及R1–R4稿均作为先导和方法边界保留。']
write('README.md','\n'.join(readme))

note='''# 核对记录

## 实际完成范围

结果前冻结protocol与单位计划；用户在新状态关联前同意共同清单及缩减程序的受限解释，10小时预算覆盖由单独resource_decision记录，不回改冻结JSON。interpretation_rules也在新状态关联前记录；PDAC旧结果此前已查看。

新增评分42单位（29 GBM173、8 GBM141、5 HGSC），复用12 PDAC评分/标签，完成54单位四程序。完整计划91单位，未评分37单位保留原因；全矩阵1760行，包含880主层、880背景层。主面板240行包含CRC和小样本未检验项；没有后验删槽位。

## 计算验收

`checks.json`状态PASS_NUMERICAL_AND_SCOPE_AUDIT_NOT_EFFICACY_VALIDATION：12,314项通过、0失败。包括冻结文件哈希；全部组合/分母；逐单位到供者等权汇总；精确符号翻转P；固定计划槽位BH；全部新评分与严格边界标签；PDAC复用记录；新输入原始矩阵哈希、原生特征背景下的总UMI和检出数；旧稿来源文件哈希。

原PDAC周期/凋亡共同基因定义与旧基因清单完全一致，相应逐细胞程序值复用；24个主签名×方法×周期/凋亡估计/P/区间与旧表匹配后直接复用，新BH另存。PDAC间质样/缺氧共同背景与去输入版本另存派生值，未改旧评分、标签或报告。

适配采用预定12细胞固定位置，三个研究均核对22个签名臂、NA/零值、检出门槛、分组边界和程序公式。官方UCell最大数值误差4.718447854656915e-16，作者BCS输出与Python公式差为0，程序直接/稀疏计算最大误差1.1102230246251565e-16。评分核对通过不是实测药敏验收，也未解除原release门禁。

## 保留的实现偏差

AnnData稀疏切片与现有SciPy私有接口不兼容，改为原H5 CSR/CSC只读流式提取，并独立核对细胞轴、原始UMI总量和检出数；没有升级环境或改变归一化背景。含中文绝对R参数在Windows编码失败，改成明确绝对Python工作目录、ASCII相对R脚本参数。详见`checks/实现调整记录.md`。

作者Beyondcell参考进程写出完整数值后以Windows 0xC0000005退出；单独加载Seurat也复现。故作者参考进程**未记录为正常退出**；只接受完整数值及缺失掩码的一致性。独立官方UCell流程与本任务既有Python BCS公式正常退出。原进程返回码、日志及Seurat-only核对保留，不掩盖失败。

R绘图有当前环境locale启动警告和jsonlite构建版本提示，绘图进程退出0，4张PNG及4张PDF均生成。实际使用R base graphics；matplotlib技能仅阅读，未作为实现，未安装新包。图2重排字体和留白，未改变数据。四张PNG逐一视觉检查，图注区分缺失、HOLD、平衡符号与零差值；PDF由同函数输出。

## 证据与解释核对

两套GBM采集中心及培养差异有来源记录；原文获取限制（403/验证页、原出版检索文本、本地官方全文）如实保留。外部检索仅解决身份/培养及技能软件引用，没有用新文献补机制。样本/培养组/供者分别保留，不由细胞数推人数。未做新恶性分类，作者标签只作组成描述。

正文每条主要结论有证据ID和文字哈希；数值正文来自实际表格。输出为代理整理的可审阅报告，不把代理检查称作人工署名核验，未标为投稿就绪。尚缺的足量独立供者、可比培养背景及恶性身份不以新增通路替代。原PDAC随机对照结论没有外推为所有药物都无生物学。

## 监督、资源与停止

当前分支未在项目监督allowlist登记，不冒用旧会话ID、不扩大registry；实际步骤、技能及验收写本任务本地记录。遵守用户禁止飞书修改及跨会话派发的明确边界，没有通知外发。原文件/旧稿/数据库/release均作为来源保留。

实际资源收束见`checks/completion_receipt.json`：从首次适配时间起计墙钟，10小时为上限；目标峰值内存2GiB是方案预算，不冒充实测峰值，未进行全进程RSS监测。磁盘按实际文件字节计。首轮证据与交付检查完成即停止，不为耗满预算追加第二轮。
'''
write('核对记录.md',note)
plan=R/'方案.md';old=plan.read_text(encoding='utf-8')
if '## 冻结后的真实决定与当前状态' not in old:
    plan.write_text(old.rstrip()+'''\n\n## 冻结后的真实决定与当前状态

上文保留冻结时记录。用户已同意固定共同清单及去输入版本受限解释，详见coverage_decision.json（关联前记录）；随后授权资源上限10小时，见resource_decision.json。原protocol.json未回改。实际首轮已完成，完整结果见README与首轮结论；未触发新的分析分支。\n''',encoding='utf-8')
print('DOCUMENTATION_WRITTEN')
