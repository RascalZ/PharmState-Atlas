from common import *
g=pd.read_csv(R/'evidence/grouping_stability.csv');p=pd.read_csv(R/'evidence/existing_16_pathway_results.csv');le=pd.read_csv(R/'evidence/existing_leading_edge_gene_support.csv')
groups=g.groupby(['kind','comparison'],dropna=False).agg(n_rows=('pdo_id','size'),n_PDO=('pdo_id','nunique'),median_rho=('rho','median'),min_rho=('rho','min'),max_rho=('rho','max'),median_S_jaccard=('S_jaccard','median'),median_R_jaccard=('R_jaccard','median')).reset_index();groups.to_csv(R/'evidence/existing_grouping_summary.csv',index=False)
gp=le.groupby(['analysis_id','mode','pathway'],as_index=False).agg(n_leading_edge=('gene','size'),n_own_score_input=('own_drug_signature_input','sum'),n_any11_score_input=('any11_drug_signature_input','sum'),n_genes_positive_9plus_PDO=('n_PDO_positive',lambda x:int((x>=9).sum())),n_genes_positive_all12_PDO=('n_PDO_positive',lambda x:int((x==12).sum())),median_n_PDO_positive=('n_PDO_positive','median'),min_n_PDO_detected_both=('n_PDO_detected_both_groups','min'))
gp.to_csv(R/'evidence/existing_leading_edge_support_summary.csv',index=False)
line='''# 现有证据整理（新增对照结果产生前）

已有证据分三层，不能彼此替代。

| 层面 | 当前能确定什么 | 仍缺什么/本次补什么 |
|---|---|---|
| 细胞排序及预测分组 | 同一批 PDO 内换 CTRP/PRISM 签名后排序低一致甚至反向；原始相关和两端 Jaccard 全部保留 | 不能称相同细胞稳定预测敏感/耐药。需要与匹配随机签名的源间一致性作参照 |
| 基因效应 | 既有四视角均有配对 edgeR 效应、12 个 PDO 的正向数、检出数和留一均值范围；逐基因表全部保留 | 全基因效应模式跨来源低一致；旧留一均值不是重新拟合。补全四视角每基因每 PDO 效应及实际留一拟合 |
| 通路富集 | 两来源 × 两方法 × E2F/G2M × 两种背景共 16 项合并正向结果，旧多重校正均 <0.05 | 合并富集不等于 12 个 PDO 分别复现；移除评分基因只能削弱直接重叠，不能排除共表达状态。需要完整匹配对照和 PDO 敏感性检验 |

本目录 `existing_16_pathway_results.csv` 包括每项 NES、旧 pooled BH 和全部 leading-edge 名称；`existing_leading_edge_gene_support.csv` 保留所有这些基因的效应、PDO 正向/检出支持和评分输入标记；`existing_primary_PDO_contributions.csv` 是既有主视角的逐 PDO 描述。

Leading-edge 是由同一合并结果选出来的，因此对这些基因再算每 PDO 平均只表示“哪些 PDO 对合并信号有贡献”，不能据此宣称独立重复。新增判断采用事先固定的完整 E2F/G2M 基因集效应，并重新做留一 PDO 的差异和富集；不会选择支持最好的 PDO 或基因。

本次新增对照的判定标准见上级 `方案.md` 与 `protocol.json`。已有真实药敏验证未通过的结论不因表达关联而改变。
'''
(R/'evidence/现有证据.md').write_text(line,encoding='utf-8')
print(groups[groups.kind.eq('source')].to_string(index=False),flush=True)
print('EXISTING_TARGETS',len(p),'NES_MIN',p.NES.min(),'OLD_BH_MAX',p.pooled_family_FDR.max(),flush=True)
