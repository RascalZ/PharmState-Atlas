from common import *
assert not (R/'protocol.json').exists()
assert json.loads((R/'checks/support_process.json').read_text())['returncode']==0
cfg=json.loads((R/'design_before_support.json').read_text(encoding='utf-8'))
sup=pd.read_csv(R/'tables/support_preflight.csv');units=pd.read_csv(R/'metadata/units.csv').fillna('')
paths=[R/'design_before_support.json',R/'metadata/units.csv',R/'metadata/selected_signatures.json',R/'metadata/fixed_program_gene_sets.json',R/'输入与来源清单.csv',R/'tables/support_preflight.csv',R/'tables/support_grid_bins.csv',R/'support_lib.R',R/'fit_models.R']
paths+=list((R/'support').glob('*'));paths+=list((R/'inputs').glob('*/cells.csv.gz'))
cfg.update(frozen_utc=now(),no_new_adjusted_associations_before_freeze=True,frozen_inputs=[{'relative_path':str(p.relative_to(R)),'sha256':sha(p),'bytes':p.stat().st_size} for p in paths],complete_case_membership='support/<unit>_members.csv.gz; RDS index vectors map to frozen inputs; all records precede fits',plan_counts={'main_registered_units':len(units),'with_cell_input':int((units.input_file!='').sum()),'base_specs':len(sup),'eligible_support_specs':int(sup.status.eq('eligible_support').sum())})
save(R/'protocol.json',cfg);save(R/'checks/protocol_freeze.json',{'utc':now(),'sha256':sha(R/'protocol.json'),'n_frozen_files':len(paths),'prior_24_result':'0/24 unchanged'})
summary=sup[sup.status=='eligible_support'].groupby(['dataset_id','cohort','version','base_model','signature_id','method','program']).agg(n_units=('unit_id','size'),n_donors=('donor_id','nunique')).reset_index();summary.to_csv(R/'metadata/frozen_eligible_denominators.csv',index=False)
(R/'方案.md').write_text('''# 有限补充分析冻结方案

本轮为已查看首轮后的定向探索。完整旧六药四程序及0/24结论原样保留；新增只限erlotinib sig-21304 CTRP、irinotecan sig-20898 GDSC、oxaliplatin sig-21426 CTRP。

四个原主条件层保留，CRC继续HOLD，背景时间/处理层不晋升。原评分、严格25%标签及四程序两种定义只读；既有的中间/边界/不可评分细胞不重分。72个登记主单位，逐单位输入和未合格原因均记录。

M0=Y~G；M1=Y~G+ns(log1p UMI,3)，四程序；M2=M1+ns(同版本周期,3)，仅三个非周期结局。各拟合先构建完整病例子集，按每协变量S/R各自5%–95%区间交集保留原标签，任何尾不足100或交集空即HOLD。实际细胞名单、供者/单位分母在新关联计算前冻结。

为落实交接中的二维支持诊断，事前采用固定合并五分位分箱，M2为二维格：两组均出现的格中，每组至少100细胞且占该组支持内细胞至少一半；不满足则HOLD。设计矩阵要求满秩，标准化条件数≤1e8；协变量基函数解释G超过95%方差则按近分离HOLD。上述是保守的本地可比性/数值屏障，不是通用科学阈值；不尝试别的分箱、降阶或函数。样条实际knots与边界随冻结子集保存，未使用lm(subset=...)。

M1和M2各有同细胞M0；共同基因M2细胞另拟合同一个M1，专门区分加周期项与筛选细胞的变化，不生成额外显著性筛选族。首轮完整样本M0另存并核对。GBM173作者malignant子集保留原标签，做共同版本M0/M1/M2。去输入仅在四研究全群体做三个结局M2及同细胞M0，不扩大到交叉的更多模型。

同供者同条件单位等权，再对供者等权。仅PDAC和GBM173至少6位供者可推断：20,000次供者bootstrap，固定20261110+键SHA256种子，精确双侧符号翻转（仍依赖零假设下对称/符号交换假设）。无细胞P。小研究或不足6位只描述。M0及共同单位/供者对照给配对解释和可用的供者区间，不给新的P/q。留一仅删去供者汇总，不重跑原始模型。

五族分别BH：主M2/UCell36、M2/Beyondcell36、M1技术96、去输入72、GBM173 malignant42。不可推断槽位仅在BH计算占1，实际P/q仍NA。旧q绝不重算。候选标准按交接：两主研究UCell主M2同时n≥6、同向、区间不跨0、36族q≤.05、留一不翻号；其他指定敏感性须可完成且方向相容，缺失/不确定反向HOLD，可信反向明确限制。小研究相反方向限制外推。

资源核对：本机约2.75GiB可用物理内存；单进程/原生单线程、每次一单位，不读取全矩阵。目标峰值2GiB（非实测承诺）、磁盘4GiB、墙钟10小时上限，逐单位RDS/CSV和回执接续。不得导入旧任务带副作用或旧预算门禁的脚本；本轮用独立代码核对等价实现。支持预检只检查键、完整病例、协变量与数值设计，未拟合新结局关联。

先以研究/单位字典序首个合格单位核对M0系数=S−R、行顺序无关、标签不改及供者等权，再完成全部固定面板。通过表示实现一致，非药效验收。完成三图、完整表和最多1–2条观察便停止；不新增队列、DE/GSEA、训练、生产、飞书或其他会话消息。当前分支不在监督登记表中，仅写本地实际技能/验收记录。
''',encoding='utf-8')
log('protocol_frozen',sha256=sha(R/'protocol.json'),n_planned=len(sup),new_adjusted_models_run=False)
print('FROZEN',len(sup),int(sup.status.eq('eligible_support').sum()),flush=True)
