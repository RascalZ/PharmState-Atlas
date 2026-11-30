from pathlib import Path
import sys,json,hashlib,datetime
R=Path(__file__).resolve().parent;P=R.parents[2];D=P/'PharmState-Research/expression/GSE217956';sys.path[:0]=[str(D/'.validation_deps'),str(D/'.scipy_compat')]
import numpy as np,pandas as pd
S=R/'summaries';now=datetime.datetime.now(datetime.timezone.utc).isoformat()
def table(df):
 def val(x):
  if pd.isna(x):return '未检验/缺失'
  if isinstance(x,(float,np.floating)):return f'{x:.3g}'
  return str(x).replace('|','/')
 return '| '+' | '.join(map(str,df.columns))+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(val(v) for v in row)+' |' for row in df.itertuples(index=False,name=None))
st=pd.read_csv(S/'stability_summary.csv');mainst=st[st.kind.eq('method')&st.primary_signature];gc=pd.read_csv(S/'DE_gene_counts.csv');mg=gc[gc.family.eq('primary_U25')];status=pd.read_csv(S/'DE_status.csv');ps=pd.read_csv(S/'patient_effect_statistics.csv');cc=pd.read_csv(S/'candidate_counts.csv');paths=pd.read_csv(S/'main_pathways.csv');pc=pd.read_csv(S/'pathway_counts.csv');ann=pd.read_csv(S/'annotation_counts.csv');src=st[st.kind.eq('source')]
tested=int(status.status.eq('TESTED_EXPLORATORY').sum());notested=status[~status.status.eq('TESTED_EXPLORATORY')];contr=pd.read_csv(R/'contrast_catalog.csv');own=json.loads((R/'assets/drug_signatures.json').read_text(encoding='utf-8'));allgenes=set().union(*[set(s['up'])|set(s['down']) for s in own]);gs=pd.read_csv(R/'group_summary.csv');primarygroups=gs[gs.primary_signature&gs.tail_fraction.eq(.25)];programs=ps[ps.kind.eq('program')&ps.method.eq('ucell_signed')&ps.feature.eq('cycle_program')]
candidate=pd.read_csv(S/'all_main_candidates_with_robustness.csv.gz');stable=candidate[candidate.outside_all11_stable_candidate];by_stable=stable.groupby('drug').agg(稳定且非输入候选=('gene','size'),三项调整方向均保留=('all3_adjustment_directions_retained','sum'),逐一移除PDO均值方向保留=('LOO_mean_direction_stable','sum')).reset_index()
overview=mg[['drug','n_PDO','n_tested','n_pooled_FDR05_absLFC05','n_candidates_outside_all11']].merge(by_stable,on='drug',how='left').fillna(0);overview.columns=['药物','配对PDO数','检验基因数','主分组候选数','非全部签名输入候选数','跨算法阈值稳定的非输入候选','其中三项调整方向保留','其中逐一移除PDO方向保留']
pathcount=pc[pc.family.eq('primary_U25')][['drug','mode','n_pathways','n_finite_P','n_pooled_FDR05']]
source_table=src[['drug','signature_id','comparison','rho_median','S_jaccard_median','R_jaccard_median']]
concordance=pd.read_csv(S/'contrast_vs_main_concordance.csv');tech=concordance[concordance.family.str.startswith('technical_')].pivot(index='drug',columns='family',values='logFC_Spearman').reset_index();tech.columns=['药物','加入周期程序后','加入UMI后','加入检测基因数后']
methodtable=mainst[['drug','rho_median','S_jaccard_median','R_jaccard_median']].copy();methodtable.columns=['药物','排序相关中位数','预测S集合Jaccard中位数','预测R集合Jaccard中位数']
cy=programs[['drug','mean_S_minus_R','bootstrap_CI95_low','bootstrap_CI95_high','n_PDO_positive','n_PDO_negative','BH_family_FDR']].copy();cy.columns=['药物','周期程序S−R均值','95%CI下限','95%CI上限','正方向PDO','负方向PDO','探索性BH值']
records=[]
for drug,a in paths.groupby('drug'):
 for mode,b in a.groupby('mode'):
  for term in ['HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT','HALLMARK_HYPOXIA','HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION']:
   z=b[b.pathway.eq(term)]
   records.append(dict(药物=drug,输入范围=mode,通路=term.replace('HALLMARK_',''),NES=z.NES.iloc[0] if len(z) else np.nan,BH=z.pooled_family_FDR.iloc[0] if len(z) else np.nan))
pd.DataFrame(records).to_csv(S/'prespecified_program_pathway_readout.csv',index=False,encoding='utf-8-sig')
report=f'''# PDAC 预测 S/R 分组与生物学探索报告

生成时间：{now}。范围：12 个 PDO、6 种药、46,693 个既定 QC 细胞；本轮为表达驱动的探索性分组，已收束。主分组称“相对预测 S/R”，不等同于实测敏感/耐药。旧回顾性药效验证结论不改判。

## 可以回答什么

签名评分可以作为可复现的表达分组工具。本轮能够检验分组是否受算法、阈值、签名来源、患者和已定义细胞状态影响，并描述其关联基因与通路。本轮不能证明分组预测真实药效，也不能从组间差异直接推出耐药机制。高低分组来自同一份 RNA 表达，随后再比较表达，存在选择引入的关联；从候选中排除打分基因仍不能彻底消除这种关联。

## 输入、注释与实际完成范围

沿用全部 46,693 个细胞；未修改旧 QC，也未按新图形排除患者。46,604 个细胞满足预设上皮标记支持规则，89 个同时满足多个谱系规则，标为混合标记支持。所有细胞的恶性状态均为 `not_assessed`，上皮标记不能证明恶性或克隆。未利用本轮结果推断恶性身份。

每个 PDO×药物内部以 UCell 带符号分数定义主分组，严格低于下四分位为预测 R，严格高于上四分位为预测 S；保留中间、边界并列、不可评分等标签。两尾各至少100细胞，有限分数至少400；未随机拆分并列值。主签名×两算法的144个PDO分组均可用：{int(primarygroups.status.eq('groupable').sum())}/144。细胞比例由分位规则限定，不能据此比较患者“耐药负担”。

76 项预设汇总比较中64项达到配对门槛，另有18项预设单协变量检查；实际完成 {tested} 项配对模型，{len(notested)} 项明确不检验。24项同状态比较中12项达到门槛；不足项不放宽阈值，不补零或并组。每项模型至少6对PDO，主组间比较均为12对。完整状态见 [DE_status.csv](summaries/DE_status.csv)。

## 算法一致性与来源稳定性

下表按PDO分别计算，再汇总中位数。Jaccard为两集合交集/并集，不能读作准确率；两算法共享同一套签名，不能当作两份独立药效证据。

{table(methodtable)}

![方法一致性](figures/01_method_agreement.png)

更换签名来源带来明显变化，全部替代来源保留如下。紫杉醇 UCell 的 CTRP/PRISM 来源排序相关中位数约0.0165，Beyondcell约−0.130；因此其结果尤其不能写成跨来源稳健。20%/30%与25%尾部分组嵌套，较高Jaccard部分由规则本身保证，不能单独证明生物学重复性。

{table(source_table)}

六药的同向与反向组体重叠均已输出，未只展示重叠较高的药对；重叠不代表药物联用效果或实测交叉耐药。

![六药重叠](figures/02_cross_drug_overlap.png)

原有 PERCEPTION 与 CaDRReS 的4条固定预处理分支，仅在共同覆盖的3药上与本轮PDO中位分数比较，共24项相关，见 [PDO_model_reference_correlations.csv](summaries/PDO_model_reference_correlations.csv)。未重跑模型、未筛选最好分支、未把PDO预测复制为细胞标签。

## 状态关联与潜在混杂

周期程序是 E2F/G2M 基因集合平均 log1p(CP10k)，并非真实细胞周期分期。原始327个周期程序符号中312个在本数据中精确匹配；EMT为195/200，缺氧191/200，凋亡159/161。评分仅对实际匹配基因取均值，没有将缺失符号补零或静默合并别名；各PDO覆盖表保留在 `by_PDO/`。吉西他滨、伊立替康和奥沙利铂的预测 S 组在12/12 PDO中均有更高周期程序分数；厄洛替尼在12/12 PDO中相反。5-FU 的该效应在本次多重比较后未达到0.05（BH约0.0558）。紫杉醇 EMT、凋亡程序差异也未达到该标准。未显著不能解释成没有生物学差异。

{table(cy)}

![患者程序差异](figures/03_patient_program_effects.png)

UMI和检测基因数同样与分组有关；例如5-FU、吉西他滨、奥沙利铂的预测S组在12/12 PDO中具有更高平均UMI。配对、TMM归一化、单协变量检查及同状态比较只用于观察结果依赖性，不能声称已排除所有混杂。每个点代表一个PDO，而不是把成千上万个细胞当独立样本。各状态为PDO内相对高低，未赋予经典型/基底型或真正恶性分型。

患者程序与组成统计使用20,000次PDO自助重采样给出均值95%百分位区间，以及全部4096种患者效应符号翻转的双侧检验；后者依赖零假设下符号对称，属于探索性统计。每种算法分别对36项程序/技术指标比较、24项相对状态比例比较、12项实际出现的谱系类别比例比较做BH。未做细胞级显著性检验。某已完整注释PDO中未出现某类别时其计数为观察到的零，不是把缺失表达补零。

部分状态差异直接涉及评分定义：按原始基因列表，厄洛替尼主签名与周期程序重叠79个；实际精确匹配的重叠为78个，其中77个在负向臂、1个在正向臂。伊立替康原始列表重叠27个，实际匹配25个且全部在正向臂。这使两者相反的周期关联具有明显的定义内成分，不能作为独立机制发现。全部签名/状态以及签名之间的同臂、反臂重叠见 [signature_state_input_overlap.csv](summaries/signature_state_input_overlap.csv) 和 [signature_pair_input_overlap.csv](summaries/signature_pair_input_overlap.csv)。

## 基因关联、输入重叠与稳健性

关键限制来自技术/状态依赖性。下面比较加入单个协变量前后，在共同已检验基因上的logFC排序相关：

{table(tech)}

加入周期程序后，厄洛替尼、伊立替康、吉西他滨、奥沙利铂的相关分别约0.107、0.167、0.202、0.331；5-FU则对UMI/检测基因数调整更敏感（约0.223/0.226）。因此，主比较的大量表达差异不能整体称为独立于周期或深度的药物特异信号。此处相关下降不是“被周期解释的比例”，单协变量模型也不是因果去混杂。同一粗分状态内保留差异，同样不能排除状态内连续周期差异。

![基因效应稳健性全表](figures/11_gene_effect_robustness.png)

原始UMI按PDO×预测组求和，edgeR 4.2.2配对QL模型（~PDO+group），正log2FC表示预测S高于R。候选摘要门槛为主六药合并BH<0.05且|log2FC|≥0.5；完整结果与低表达未检验基因均保留。全部11套签名输入并集含{len(allgenes)}个符号。

{table(overview)}

“跨算法阈值稳定的非输入候选”仅表示：不在全部11套签名输入并集中，且Beyondcell25%、UCell20%/30%比较保留方向；这不是独立验证。三项调整指分别加入平均log1p(UMI)、检测基因数或周期程序。逐一移除PDO检查针对配对logCPM均值方向，未声称每次重新拟合全部edgeR模型。所有替代来源及可用同状态结果在 [完整稳健性对照](summaries/contrast_vs_main_concordance.csv) 中保留。

`DE_FDR/`和每药完整稳健性表还记录每个基因实际在多少PDO中任一组/两组有原始计数，不能把模型纳入12对PDO误读为每个基因均有12位患者的表达证据。技术调整初次运行中，个别仅一个PDO有计数的基因出现极小负F且P=1；核查本地实现与原始计数后，仅将通路排名的这类F映射到数值边界0，原始logFC/P/FDR保留，并给出数值标记。完整初次失败、恢复日志与解释保留；这些基因的非零logFC不是可重复药物效应。

![输入重叠](figures/08_gene_association_counts.png)

患者效应图最多取每药符合上述规则且合并BH最小的3个基因，仅作说明；选择规则固定，完整候选表见 [all_main_candidates_with_robustness.csv.gz](summaries/all_main_candidates_with_robustness.csv.gz)。误差线是配对TMM-logCPM均值的近似t区间，和edgeR模型的logFC不是同一个估计量。

![患者基因效应](figures/09_candidate_patient_effects.png)

## 通路结果与循环性检查

使用本地固定的50个Hallmark v2025.1人类基因集合，按全部已检验基因的 sign(logFC)×sqrt(F) 排序，fgsea 1.30.0，minSize15/maxSize500，nPermSimple10000、eps0、seed20261105。极小负F的数值边界处理单独记录，原始F/P/logFC未改变。无显著性预筛选后才富集。

每项比较均计算完整输入与去除全部11套打分输入两种结果。通路和leading edge的输入重叠、实际匹配基因数、无法估计结果均单列；跨六药BH在两种输入范围中分别计算。删除打分基因只减轻直接重叠，不消除表达定义分组造成的选择性。

{table(pathcount)}

![全部Hallmark](figures/10_all_Hallmark_pathways.png)

全表包括阴性和反向结果；完整背景、leading edge见 [all_pathways.csv.gz](summaries/all_pathways.csv.gz)，同一程序的预设读数见 [prespecified_program_pathway_readout.csv](summaries/prespecified_program_pathway_readout.csv)。NES为排序富集方向，不能直接改写成通路激活或抑制。

## 不可用项、阴性结果与边界

{table(notested[['drug','stratum','n_complete_PDO_pairs','status']])}

本研究只有一个PDAC研究的12个PDO，患者身份沿用已有映射，并无本轮独立基因型身份确认；培养代次和药效实验是否完全对应到同一批次仍有限制。本轮不是跨研究重复。样本量为12个PDO，置信区间和患者影响检查用于显示不确定性。固定尾部分组产生的比例差异不能作为患者耐药负担。共享签名的两种评分以及相同表达数据中的差异分析均不能替代独立药效观察。

旧回顾性验证保留：主终点为增殖抑制AUC时，六药平均Spearman约UCell0.079、Beyondcell0.065，未通过原冻结预测推进条件；本次表达关联不改变该结论，见 [旧验证报告](../../scoring/signature_validation_20261105/验证报告.md)。

## 本轮终点与有限下一步

已一次覆盖全部12 PDO和六药，不再拆原6/新增6，不追加小批次或更换签名来源追求显著。下一步首先由研究者审阅“哪些关联跨算法/来源/状态仍保留、哪些主要反映周期或深度”；若进入下一阶段，再在两套GBM中检验同癌种跨研究重复。GBM与PDAC不能合称同癌种独立重复。本轮没有启动GBM、五套全量分析、迁移、重训练、生产网站导入或飞书文档编辑。

## 文件与复现

每个 `by_PDO/pdac*/cell_prediction_labels.csv.gz` 包含所有细胞、药物、签名、方法、连续分数、尾部阈值、分组和原因；共识/分歧标签另见同目录 `consensus_labels.csv.gz`。`pseudobulk/` 保存原始计数与配对样本表；`DE/` 保存原始检验，`DE_FDR/` 增加跨比较BH；`summaries/` 保存患者效应和完整稳健性；`figures/` 保存PNG和PDF；`protocol.json`、`numerical_amendment.json`、`acceptance.json`及`delivery_manifest.json`记录规则、数值修正和验收。复跑命令见 `复现说明.md`。

Results文字为待研究者审阅草稿，内部数值与文件由本次程序核对；未虚构人工审阅或投稿批准。全文证据索引见 `draft_evidence_manifest.json`。

## 方法与注释来源

标记支持规则参考PDAC原始研究中的谱系标记使用，并非经其验证的自动分类器：[2020年PDAC单细胞研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC7523332/)、[2025年PDAC原始研究](https://www.nature.com/articles/s41392-025-02265-0)。本项目采用的阈值是本轮预设规则，不能据这些文献认定其灵敏度或特异度。

统计软件方法参考 [edgeR官方文档](https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf) 和 [fgsea官方教程](https://bioconductor.org/packages/release/bioc/vignettes/fgsea/inst/doc/fgsea-tutorial.html)；运行版本以本地R会话记录为准，未升级软件。

流程技能软件引用：Kassis T, Agarwal V, He Y, Patel D, Brueckner AM. Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents. 2026. [doi:10.48550/arXiv.2609.00065](https://doi.org/10.48550/arXiv.2609.00065)，本次核查页面为2026-09-02修订版。该引用记录流程工具贡献，不作为药效或生物学证据。
'''
(R/'探索报告.md').write_text(report,encoding='utf-8')
lines=[
('C001','E001,E002,E003',f'沿用既定QC后，本轮纳入12个PDO的46,693个细胞；46,604个细胞有上皮谱系标记支持，89个有混合标记支持，所有细胞的恶性状态均未核准。'),
('C002','E001,E004','在每个PDO及药物内部，依据UCell分数的严格上下四分位定义相对预测S/R，Beyondcell独立分组作计算参照，并保留中间、并列及未评分细胞。'),
('C003','E004',f'六药的UCell/Beyondcell细胞排序相关中位数范围为{mainst.rho_median.min():.3f}至{mainst.rho_median.max():.3f}；预测S集合Jaccard中位数范围为{mainst.S_jaccard_median.min():.3f}至{mainst.S_jaccard_median.max():.3f}。'),
('C004','E004','签名来源敏感性明显：紫杉醇UCell的CTRP与PRISM排序相关中位数约0.016，Beyondcell约−0.130，未支持跨来源一致分组。'),
('C005','E005','在PDO配对的表达程序比较中，吉西他滨、伊立替康和奥沙利铂的预测S组在全部12个PDO中均有更高周期程序分数，而厄洛替尼在全部12个PDO中均呈相反方向。该程序为表达代理，不能等同于真实周期分期或药效。'),
('C010','E010','基因效应对状态/技术调整敏感：加入周期程序后，厄洛替尼、伊立替康、吉西他滨、奥沙利铂的logFC排序与主模型的相关分别约0.107、0.167、0.202、0.331；5-FU加入UMI或检测基因数后的相关约0.223、0.226。这表明结果依赖于状态或技术因素的处理，不能整体视为药物特异信号。'),
('C006','E006,E007',f'基于原始UMI的患者配对伪bulk分析完成{tested}项模型；预设同状态比较中12项因完整配对PDO不足6个而未检验。主六药共检验{int(mg.n_tested.sum())}个药物–基因组合，其中{int(mg.n_pooled_FDR05_absLFC05.sum())}个组合满足探索性合并BH<0.05及绝对log2FC≥0.5。'),
('C007','E007',f'排除全部11套打分签名输入并要求Beyondcell25%、UCell20%/30%方向保留后，共保留{len(stable)}个药物–基因候选组合；这些是表达关联候选，仍存在表达定义分组带来的选择性，不构成独立药效或机制验证。'),
('C008','E008','对全部Hallmark通路同时提供完整基因排序与移除全部评分输入后的富集结果，保留每项基因匹配、输入重叠和多重比较记录；删除评分基因不能完全消除循环性。'),
('C009','E009','本轮预测分组探索未改变旧回顾性药效验证结论：以增殖抑制AUC为主终点时，UCell与Beyondcell的六药平均Spearman约0.079和0.065，均未通过原冻结的预测推进条件。')]
draft='# 主干 Results 草稿：PDAC 表达驱动的相对预测分组\n\n供研究者审阅；尚无人工证据签核，不是投稿定稿。S/R始终表示相对预测分组。\n\n'+'\n\n'.join(f'{text} [claim:{cid}] [evidence:{eid}]' for cid,eid,text in lines)+'\n'
(R/'Results草稿.md').write_text(draft,encoding='utf-8')
pd.DataFrame([dict(claim_id=cid,evidence_ids=eid,text_sha256=hashlib.sha256(text.encode()).hexdigest(),analysis_intent='exploratory',human_verified=False) for cid,eid,text in lines]).to_csv(R/'draft_claims.csv',index=False)
evidence={'E001':'protocol.json','E002':'preparation_complete.json','E003':'summaries/annotation_counts.csv','E004':'summaries/stability_summary.csv','E005':'summaries/patient_effect_statistics.csv','E006':'summaries/DE_status.csv','E007':'summaries/all_main_candidates_with_robustness.csv.gz','E008':'summaries/main_pathways.csv','E009':'../../scoring/signature_validation_20261105/验证报告.md','E010':'summaries/contrast_vs_main_concordance.csv'}
manifest=[dict(evidence_id=k,path=v,sha256=hashlib.sha256((R/v).read_bytes()).hexdigest(),agent_file_checked=True,human_verification='pending') for k,v in evidence.items()]
(R/'draft_evidence_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
(R/'summaries/key_results.json').write_text(json.dumps({'n_tested_models':tested,'n_not_tested':len(notested),'n_main_gene_tests':int(mg.n_tested.sum()),'n_main_gene_drug_candidates':int(mg.n_pooled_FDR05_absLFC05.sum()),'n_outside_input_stable_gene_drug_candidates':len(stable),'all11_input_gene_union_size':len(allgenes),'per_drug':overview.to_dict('records')},ensure_ascii=False,indent=2),encoding='utf-8')
print('REPORT_AND_RESULTS_DRAFT_CREATED',flush=True)
