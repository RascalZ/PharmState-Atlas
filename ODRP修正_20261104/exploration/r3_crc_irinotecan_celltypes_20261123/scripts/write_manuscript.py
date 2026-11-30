"""Generate the review copy and one-page brief directly from the checked outputs."""
from common import *

MS=TASK/"manuscript"
NORMAL_REF="https://doi.org/10.1038/s41467-025-68247-6"
YU="https://doi.org/10.1002/ijc.70103"
SUPPLEMENT="https://pmc-oa-opendata.s3.amazonaws.com/PMC12541563.1/IJC-157-2619-s001.pdf"
GSE="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294559"
GSM="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9367085"
FULL="mean log1p(CP10k)"

def markdown(path, content):
    path.write_text(content.strip()+"\n",encoding="utf-8")

def signed(v):
    return f"{v:+.4f}".replace("-","−")

def main():
    d=read(TAB/"donor_positions.csv")
    q=read(TAB/"type_effects.csv")
    o=read(TAB/"method_support_overlap.csv")
    cv=read(TAB/"normal_reference_cv.csv").set_index("lineage")
    z=d[d.tissue.eq("normal")].set_index(["donor","method"],verify_integrity=True)
    g=q[q.status_within.eq("estimated")]
    assert len(g)==2 and set(g.donor)=={"P006"} and set(g.lineage)=={"absorptive"}
    assert set(g.method)==set(METHODS) and d.n_types.ge(2).sum()==0
    assert d.loc[d.tissue.eq("tumor"),"n_types"].eq(0).all()
    assert all(z.loc["P006","final_S"]+z.loc["P006","final_R"]>0)
    assert set(cv.index[cv.valid])=={"absorptive","goblet","enteroendocrine"}
    uu,bb=(z.loc["P006",m] for m in METHODS)
    p005=d[d.donor.eq("P005")&d.tissue.eq("tumor")].set_index("method")
    sharing=o[(o.unit_id==uu.unit_id)&o.scope.eq("retained_same_type")].iloc[0]
    nuclei=sum(d.drop_duplicates("unit_id").n_scored_input)
    known=sum(d.drop_duplicates("unit_id").n_reference_labelled_input)
    total_normal=sum(d[d.tissue.eq("normal")].drop_duplicates("unit_id").n_scored_input)
    fail_type=q[q.reference_lineage_valid & q.status_within.eq("HOLD")]
    max_gob_R=int(fail_type.loc[fail_type.lineage.eq("goblet"),"R_before_depth"].max())
    max_eec_R=int(fail_type.loc[fail_type.lineage.eq("enteroendocrine"),"R_before_depth"].max())
    uroll=z.xs(METHODS[0],level="method")
    broll=z.xs(METHODS[1],level="method")
    def group_gap(x):
        a=x.B_unknown_S.sum()/x.original_B_S.sum()
        b=x.B_unknown_R.sum()/x.original_B_R.sum()
        return f"{100*a:.1f}%／{100*b:.1f}%"
    def row(name,x):
        return (f"| {name} | {x.original_B_S}/{x.original_B_R} | {signed(x.original_B_164_M1)} | "
                f"{x.final_S}/{x.final_R} | {signed(x.same_nuclei_M1)} | {signed(x.selection_same_nuclei_minus_original_M1)} |")
    main_table=f"""
| 评分法 | 原 RNA 支持 S/R | 原 M1 差 | 吸收型入模 S/R | 同类型 M1 差 | 换核后变化 |
| --- | ---: | ---: | ---: | ---: | ---: |
{row('UCell',uu)}
{row('Beyondcell',bb)}
""".strip()
    unknown=(f"正常 PDO 中按核数计，UCell 的 S/R 未能可靠归类比例为 {group_gap(uroll)}，"
             f"Beyondcell 为 {group_gap(broll)}。S 侧未归类比例较高分别出现在 8/9 和 9/9 位供者，"
             "两法差距最大均为 P005。")
    one=f"""
# 伊立替康分组与周期 RNA｜九对结直肠类器官

**只有 P006 的邻近正常培养物能回答同类型的问题。** 在推定为吸收型上皮、测序深度可比的核里，伊立替康高分组的 164 基因周期 RNA 比低分组高 {signed(uu.same_nuclei_M1)}（UCell）及 {signed(bb.same_nuclei_M1)}（Beyondcell）。表中差均为高减低，单位为基因平均 log1p(CP10k)。[逐供者图](figures/R3_irinotecan_celltype_donors.pdf)

{main_table}

P006 的两法共享 {sharing.shared_n:,} 个入模核。各法保留原共同支持核的 {100*uu.final_coverage_all:.1f}% 和 {100*bb.final_coverage_all:.1f}%。三个同核读数在各法内相同，每法唯一可比的类型权重为 1。**组成贡献 0/36 可估，肿瘤与正常的同类型配对差两法均 0/9 可估。** [权重与实际预测均值](tables/type_weights.csv) · [逐人配对资格](tables/paired_tumor_normal_type_scope.csv)

原 RNA 结果在 {nuclei:,} 个原生核、18 份培养物上复现。原 164 基因 M1 两法在正常侧均 9/9 正向，肿瘤侧均 8/9 正向。P005 肿瘤的原差为 {signed(p005.at[METHODS[0],'original_B_164_M1'])} 和 {signed(p005.at[METHODS[1],'original_B_164_M1'])}，均接近零。正常的外部推定标签覆盖 {known:,}/{total_normal:,} 个核。{unknown} [核数与覆盖](tables/denominators.csv) · [逐类型效应与原因](tables/type_effects.csv)

**可进入 R3 的是 P006 这一条探索性同类型观察。** 其余正常位置的主要阻塞是两尾核数不足。杯状和肠内分泌类型的低分尾在深度筛选前最多分别有 {max_gob_R} 和 {max_eec_R} 个 B 支持核。肿瘤侧 18/18 个位置缺可核验的亚型归属。解决标签阻塞需要作者提供按 GEX 文库和原生条码连接的逐核类型、未分类和质控状态，或对应的逐核处理对象及映射。[R3 Results](manuscript/Results.md) · [Methods](manuscript/Methods.md) · [来源与阻塞](资料核查与HOLD.md)
"""
    markdown(TASK/"一页结论.md",one)
    results=f"""
# R3 Results 补段｜结直肠 PDO 的上皮类型内比较

GSE294559 九位供者的 18 份肿瘤和邻近正常培养物共纳入 {nuclei:,} 个原生 RNA 核。原 164 基因深度调整差在两法中均为正常 9/9、肿瘤 8/9 正向。P005 的肿瘤差接近零（UCell {signed(p005.at[METHODS[0],'original_B_164_M1'])}，Beyondcell {signed(p005.at[METHODS[1],'original_B_164_M1'])}）。公开资料缺少可连回原生条码的作者亚型表。正常侧的独立类器官参考留一供者核验支持吸收型上皮、杯状和肠内分泌三类，覆盖 {known:,}/{total_normal:,} 个正常核。{unknown} [复现与分母](../tables/denominators.csv) · [参考留出核验](../tables/normal_reference_cv.csv) · [来源](../tables/source_inventory.csv)

类型内两组均有共同测序深度支持的结果来自同一位供者 P006 的邻近正常培养物。吸收型上皮核的高分减低分差为 {signed(uu.same_nuclei_M1)}（UCell，S/R {uu.final_S}/{uu.final_R}）及 {signed(bb.same_nuclei_M1)}（Beyondcell，{bb.final_S}/{bb.final_R}），原全培养物的 M1 差分别为 {signed(uu.original_B_164_M1)} 和 {signed(bb.original_B_164_M1)}。原比例标准化、等比例标准化与同核 M1 在各法内重合，因为每法只保留一个类型。按供者计，两法各 1/9 可估且共同可估仅 P006。全部 36 个位置的组成贡献均无法估计。肿瘤侧两法各 0/9 有可估的同类型差，故无合格的类型配对。312 基因敏感性在相同吸收型核上的差为 {signed(uu.same_M1_RNA_312_sensitivity)} 和 {signed(bb.same_M1_RNA_312_sensitivity)}。所有数值单位为基因平均 log1p(CP10k)。[供者图](../figures/R3_irinotecan_celltype_donors.pdf) · [类型与权重](../tables/type_weights.csv) · [312 基因敏感性](../tables/cycle312_same_B_support_sensitivity.csv)
"""
    markdown(MS/"Results.md",results)
    methods=f"""
# R3 Methods 补段｜结直肠 PDO 的上皮类型内比较

## 样本和分组

在既有 GSE294559 配对 RNA 结果已知后，预先登记本轮探索分析。使用 P001–P009 的同供者肿瘤与邻近正常来源 PDO。原研究两侧的初始扩增培养基不同，第 3–7 天均使用分化培养基。核键结合供者、来源、作者 GEX GSM、文库和原生 10x 条码，原生 RNA UMI 来自 18 个作者 H5 的 Gene Expression 轴。固定 GDSC 伊立替康 sig-20898 的 UCell 和 Beyondcell 原 S/R，分别用每份培养物中原来严格高于 Q75 或低于 Q25 的核。中间分、边界并列、未评分及不可分类项保留。逐法复用原 B RNA 支持核，完整培养物的评分和两尾资格由原分析核验。周期结局为去掉 11 条药物签名输入后 164 个固定基因的平均 log1p(CP10k)。312 基因版限于其既有 B 支持核内进行敏感性检查。[作者补充方法](<{SUPPLEMENT}>) · [Yu 等](<{YU}>) · [GSE294559](<{GSE}>) · [冻结方案](../protocol.json)

## 类型核验

核查公开 GSE294559 文件、作者代码和附件是否提供完整类型成员。图示中的正常手工类型、相邻原发组织参考投射、肿瘤的 NMF 分化或增殖程序及正常向肿瘤的投射分别审查。作者过滤后的逐核对象与最终标签映射缺失。正常侧用 Capeling 等的公开正常结肠 PDO 参考，限 GSM9367085 Microwell Experiment 1、No_Cytomix、HTO 单体和可唯一确定的 DNW9、DNW14、DNW15，采用 3,264 个细胞的作者 `final_annotations`。参考为整细胞 scRNA，其微孔培养在播种后第 3 天撤 EGF 促进分化。将成熟和未成熟吸收细胞以及成熟和未成熟杯状细胞各合并一次。干细胞与肠内分泌单列。TA 等周期相关或罕见标签进入拒分背景。肿瘤侧因缺适用的外部亚型真值而保留未知。[正常 PDO 参考研究](<{NORMAL_REF}>) · [参考数据](<{GSM}>) · [作者和参考来源核验](../资料核查与HOLD.md)

参考基因面板去除 11 条签名输入并集、完整 312 周期基因、Seurat S/G2M 和预列周期标志。参考面板表达为 log1p(1,000 × 该基因 UMI／允许面板总 UMI)，训练每折只保留在至少两位训练供者各至少五个细胞检出且在每份正常目标文库有唯一 GEX 轴的基因。按类型等权，同类型内供者等权，做岭多项 logistic 回归（0.025）。每折完整留出一位参考供者，基因筛选、标准化和拟合均用其余供者。核至少检出四个面板基因和两个胜出类型标志，最大概率 ≥0.65、较第二概率高 ≥0.18。参加主比较的类型至少有五个合格标记，在至少两位留出供者中各有 ≥30 个真值细胞，合并精确率 ≥0.75、召回率 ≥0.45，且至少两位各有 ≥20 次预测且精确率 ≥0.60。拒分计入召回率分母。通过的类型及各组核数先于新效应封存。通过验证的模型应用到邻近正常单核数据，结果均标为参考推定的探索性标签。[参考冻结方案](../reference_protocol.json) · [留出供者结果](../tables/normal_reference_cv_by_donor.csv) · [类型支持封存](../checks/type_support_freeze.json)

## 类型内模型和等组成差

每位供者每一来源各法在原 B 的 S/R 中独立取类型，两组各以 RNA UMI 的 log1p 深度求第 5–95 百分位（R type 7），取含端点的共同范围。共同范围前后均须每尾至少 100 个核。共同范围内至少四个深度值，合并深度五分位混合箱须含每尾至少 100 个核且占该尾至少一半。模型设计要求秩 5、标准化条件数 ≤10⁸、组别对截距与样条回归的残差方差比例 ≥0.05，各组结局方差 >10⁻¹²。以原 M1 的组别指示量和三自由度自然样条拟合周期评分。各类型的 S 和 R 预测均值在该类型实际入模核的同一合并深度分布上求平均。将所有可比类型的核合并，复算同核的 M1。保留组成的差按各组在该并集的实际类型比例加权。等组成差用两组各类型比例的等权平均加权类型内 S−R。原比例标准化差减去等组成差为描述性的组成贡献，至少两个可比类型才报告。记录原 M1 到同核 M1 的核选择变化、同核 M1 到原比例标准化的估计量变化和组成重加权变化。[逐核支持](../support/final_models/) · [类型门槛](../tables/type_eligibility.csv) · [权重](../tables/type_weights.csv)

汇总按供者等权，两法分报，并列共同可估供者。预设至少三位供者给留一，至少六位以固定种子 208982026 做 20,000 次整位供者重抽，报告描述性 95% 百分位区间。来源配对在整位供者块内保留。类型及组成配对限于两侧均通过资格且类型含义可比的供者，实际无合格配对。两法有共享核，单核计数描述估计支持量。非零绝对差小于 0.01 标为近零。[等权供者汇总](../tables/donor_summary.csv) · [留一](../tables/leave_one_donor_out.csv) · [两法实际共享核](../tables/method_support_overlap.csv)
"""
    markdown(MS/"Methods.md",methods)
    discussion="""
# R3 Discussion 补段

在 P006 邻近正常培养物，通过外部参考推定的吸收型上皮核中，两种评分法的伊立替康高低分组仍有正向周期差，幅度小于该培养物全核 RNA 支持集。两个结果来自同一培养物并共享 466 个入模核，属于同一位供者的两种分组观察。各法只有一个可比上皮类型，缩小发生在改用这批核并重拟合深度样条时。全队列层面的组成贡献与肿瘤—正常同类型差仍待可比标签和两尾共同支持。

正常参考来自独立供者的微孔培养整细胞 RNA，目标为结直肠癌患者的邻近正常来源单核 RNA，两种培养和测量条件都可能影响类型归属。正常培养物的分组覆盖明显不均，特别是较多高分核未归类或达不到支持门槛。同类型内仍有分化、应激与残余深度差可能与签名共同变化。当前观察仅适用于已测的九对培养物及 P006 这一可估类型位置，终点为相对表达分组的描述性关联。[类型资格](../tables/type_eligibility.csv) · [按组拒分及核数](../tables/label_counts_by_group.csv)
"""
    markdown(MS/"Discussion.md",discussion)
    markdown(MS/"一句局限.md","正常单核标签由独立整细胞 PDO 参考推定，且分组覆盖不均，只有一位供者有同类型支持，肿瘤侧缺可核验的亚型键，因此组成贡献及肿瘤—正常的同类型配对差均无法估计。")
    caption="""
# 图注｜结直肠类器官的伊立替康分组与上皮类型内周期 RNA

A、C 为 P001–P009 的肿瘤来源 PDO，B、D 为同供者的邻近正常来源 PDO。上行为 UCell，下行为 Beyondcell。圆点为原 B RNA 支持核上校正测序深度的 164 基因 M1 差，方块为确切保留核重拟的 M1 差，三角和菱形为同一批核用原比例与两组共同类型比例加权的差。横轴为高分 S 减低分 R 的基因平均 log1p(CP10k)。右侧按 S/R 给原 B、已推定类型的 B 及最终可估入模核数。P006 正常两法各只有吸收型一种可比类型，三个同核读数重合，组成贡献为 HOLD。其余点位只显示原 M1 和实际分母。竖带标示绝对差小于 0.01，横带保留 P005。无标记代表相应新差值不可估。按供者数计同类型结果只有 1 位，故不显示供者区间。[图源](../figures/R3_irinotecan_celltype_donors_source.csv) · [图源权重](../figures/R3_irinotecan_celltype_donors_weights.csv)
"""
    markdown(MS/"图注.md",caption)
    save(CHECK/"manuscript_evidence_map.json",{
        "scope":"Draft for investigator review. Source assets checked; no submission decision.",
        "claim_locations":[
            {"claim":"cohort, author scope and original effect", "support":["tables/native_axes.csv","tables/baseline_replay.csv","tables/source_inventory.csv"],
             "external":["https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294559",YU]},
            {"claim":"normal reference identity and label qualification","support":["reference_protocol.json","tables/normal_reference_cv.csv","tables/reference_source_receipts.csv"],
             "external":[NORMAL_REF,GSM]},
            {"claim":"P006 exact estimates, differential coverage, all composition and paired HOLD",
             "support":["tables/donor_positions.csv","tables/type_effects.csv","tables/type_weights.csv","tables/paired_tumor_normal_type_scope.csv","checks/independent_donor_lm.csv"]}
        ]})
    print("MANUSCRIPT_READY",nuclei,known,max_gob_R,max_eec_R)

if __name__=="__main__":
    main()
