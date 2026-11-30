"""Generate the author-review R3 revision and concise takeaways from the verified tables."""
import re

from common import *
from summarize import A,B,SUMMARY,FINDINGS

PAPER = TASK/"manuscript"
OLD_PAPER = PREVIOUS/"manuscript"
LABELS = {"ucell_signed":"UCell","bcs":"Beyondcell"}
A_FIG = "R3_A_same_nucleus_irinotecan"
B_FIG = "R3_B_tumour_normal_irinotecan"


def num(x,d=4):
    return "—" if pd.isna(x) else f"{x:+.{d}f}".replace("-","−")


def series(summary,branch,m,k,scope="own",version=REDUCED):
    x = summary[(summary.branch==branch)&(summary.method==m)&(summary.metric==k)&
                (summary.donor_scope==scope)&(summary.version==version)]
    assert len(x)==1
    return x.iloc[0]


def historical(name):
    old = (OLD_PAPER/name).read_text(encoding="utf-8-sig")
    def link(hit):
        p = hit.group(1)
        if p.startswith(("http://","https://","#")):
            return hit.group(0)
        path,sep,anchor = p.partition("#")
        return "]("+Path(os.path.relpath((OLD_PAPER/path).resolve(),PAPER)).as_posix()+sep+anchor+")"
    return re.sub(r"\]\(([^)]+)\)",link,old)


def ci(item):
    return f"[{num(item.CI95_low)}, {num(item.CI95_high)}]" if pd.notna(item.CI95_low) else "—"


def loo(item):
    return f"[{num(item.LOO_min)}, {num(item.LOO_max)}]" if pd.notna(item.LOO_min) else "—"


def a_sentence(f):
    m = f["method_counts"]
    k,j = m["ucell_signed"],m["bcs"]
    shared = f["A_n_common"]
    same = f["A_n_joint_RNA_and_ATAC_positive_both_methods"]
    if not shared:
        return (f"同核片段分析中，UCell 有 {k['n_A_estimated']}/9 位、Beyondcell 有 {j['n_A_estimated']}/9 位可估，"
                "两法共同可估为 0/9，队列层面的染色质方向待判定。")
    return (f"同核 E2F 样位点开放差在 UCell 为 {k['n_A_ATAC_positive']}/{k['n_A_estimated']} 位正向，"
            f"Beyondcell 为 {j['n_A_ATAC_positive']}/{j['n_A_estimated']} 位，"
            f"两法共同可估的 {shared} 位中有 {same} 位两法的 RNA 与 ATAC 都正向。")


def b_sentence(f,s):
    ks = [f["method_counts"][m] for m in METHODS]
    a,b = [series(s,"B",m,"delta_tumor_minus_normal") for m in METHODS]
    p = f["B_n_joint_positive_both_tissues_both_methods"]
    if not f["B_n_common"]:
        return "配对正常 PDO 暂无两法共同可估的供者，重复出现的程度待判定。"
    return (f"邻近正常 PDO 也见到正向周期差，UCell 为 {ks[0]['n_B_normal_positive_paired']}/{ks[0]['n_B_paired']} 位、"
            f"Beyondcell 为 {ks[1]['n_B_normal_positive_paired']}/{ks[1]['n_B_paired']} 位，"
            f"两法共 {p}/{f['B_n_common']} 位在肿瘤和正常培养物中同时正向，"
            f"肿瘤减正常的供者均值分别为 {num(a['mean'])} 和 {num(b['mean'])}。")


def a_summary(f):
    k = f["A_conclusion"]
    if k=="DIRECTION_SUPPORTED_IN_CRC":
        return "达到本轮预定的队列内染色质方向条件，支持将其作为定向复核写入 R3。"
    if k=="NO_CONSISTENT_ATAC_DIRECTION":
        return "同核结果未达到本轮预定的队列内方向条件，染色质证据按供者描述并放入补充。"
    return "两法共同可估供者数少于预定的六位，队列内染色质方向保留 HOLD。"


def negative_atac(a):
    donors = a.loc[a.same_ATAC_Z_M2.lt(0),"donor"].drop_duplicates().tolist()
    lines = []
    for donor in donors:
        z = a[a.donor.eq(donor)].set_index("method")
        values = [f"{name} 的 RNA 差为 {num(z.loc[m,'same_RNA_M2'])}，ATAC Z 差为 {num(z.loc[m,'same_ATAC_Z_M2'])}"
                  for m,name in LABELS.items()]
        lines.append(f"{donor} 有 ATAC 反向估计。"+"。".join(values)+"。")
    return " ".join(lines)


def r3_results(a,b,s,f):
    z1 = "### GSE294559 同核周期 RNA 与 E2F 样位点开放"
    ct = "checks/motif_scan.json"
    m = load(TASK/ct) if (TASK/ct).exists() else {"n_hits":None}
    qc = read(TABLE/"atac_fragment_qualification.csv")
    source = read(TABLE/"atac_source_receipts.csv")
    hit = f"，其中 {m['n_hits']:,} 个含固定 E2F 模体" if m["n_hits"] is not None else ""
    qca = f"九份 H5 的原生峰表各有 152,867–213,201 个峰，经合并和过滤后保留 345,480 个共同峰{hit}。"
    qcb = (f"完成片段重计数的供者为 {int(source.fragment_status.eq('PASS').sum())}/9 位，"
           f"获得有限 chromVAR Z 的供者为 {int(source.motif_status.eq('PASS').sum())}/9 位。")
    if source.fragment_status.eq("PASS").any():
        qca += (f"有通过片段计数的供者中，精确匹配作者条码共 {int(qc.n_with_fragment.sum()):,} 个核，"
                f"ATAC 质控后留下 {int(qc.n_ATAC_QC.sum()):,} 个。")
    qcs = read(TABLE/"atac_motif_chromosome_distribution.csv")
    if len(qcs):
        qcp = qcs.loc[qcs.fraction_motif_assignments.idxmax()]
        qca += (f"供者内任一染色体的模体峰片段计数份额最高为 {qcp.fraction_motif_assignments:.1%}（{qcp.donor}，{qcp.chromosome}）。")
    diag = read(TABLE/"atac_count_unit_diagnostics.csv")
    lost = diag.fraction_motif_assignments_excluded_all_QC.dropna()
    if len(lost):
        qca += f"单个供者中，ATAC 质控排除的核占该供者初始模体峰片段计数的比例最多为 {lost.max():.1%}。"
    qcb += (" [片段及分数资格](../tables/atac_source_receipts.csv) · [ATAC 质控分布](../tables/atac_qc_distributions.csv)"
            " · [切点和片段分母诊断](../tables/atac_count_unit_diagnostics.csv)"
            " · [染色体贡献](../tables/atac_motif_chromosome_distribution.csv)")
    h = ["| 方法 | 可估／登记 | 原 RNA M1 | 同核 RNA M1 | 同核 RNA M2 | 同核 ATAC M2 [95%区间] | ATAC 正向、留一范围 |",
         "|---|---:|---:|---:|---:|---:|---|"]
    for k,mn in LABELS.items():
        h0,h1,h2,h3 = [series(s,"A",k,n) for n in ("old_RNA_M1","same_RNA_M1","same_RNA_M2","same_ATAC_Z_M2")]
        n = int(h3.n)
        influence = f"，最大影响 {h3.largest_influence_donor}" if pd.notna(h3.largest_influence_donor) else ""
        h.append(f"| {mn} | {n}/9 | {num(h0['mean'])} | {num(h1['mean'])} | {num(h2['mean'])} | "
                 f"{num(h3['mean'])} {ci(h3)} | {int(h3.positive)}/{n}，{loo(h3)}{influence} |")
    atable = "\n".join(h)
    p = a[a.donor.eq("P005")].set_index("method")
    p_eff = [p.loc[m] for m in METHODS]
    p_hold = ["不可估" if pd.isna(r.same_ATAC_Z_M2) else num(r.same_ATAC_Z_M2) for r in p_eff]
    p_rna = ["不可估" if pd.isna(r.same_RNA_M2) else num(r.same_RNA_M2) for r in p_eff]
    p005 = (f"P005 的原 164 版 RNA M1 为 {num(p_eff[0].old_RNA_M1)}（UCell）和 {num(p_eff[1].old_RNA_M1)}"
            f"（Beyondcell）。对应同核 RNA M2 为 {p_rna[0]} 和 {p_rna[1]}，同核 ATAC Z 差为 {p_hold[0]} 和 {p_hold[1]}。"
            f" [图 A](../figures/{A_FIG}.pdf) · [逐供者 A](../tables/A_donor_effects.csv) · [P005](../tables/P005_exception.csv)")
    za = "\n\n".join(filter(None,(z1,qca+qcb,a_sentence(f)+a_summary(f),atable,
                     "表内四个等权均值均限于各法可估同核比较的供者。原 RNA M1 来自这些供者各自的原 RNA 支持集。",
                     p005,negative_atac(a))))
    z2 = "### 同一供者的肿瘤与邻近正常来源 PDO"
    q = read(TABLE/"normal_input_qualification.csv")
    ready = q.eligibility.isin(["PASS","PARTIAL"])
    n_nuclei = int(q.loc[ready,"nuclei_positive_RNA"].sum()) if ready.any() else 0
    bstart = (f"作者身份表对应九对培养物。{int(ready.sum())}/9 份正常 PDO 通过 RNA 输入及至少一版固定基因资格，"
              f"共 {n_nuclei:,} 个有 RNA UMI 的核。两种评分各在同一个培养单位内取原阈值规则。"+b_sentence(f,s))
    t = ["| 周期基因数 | 方法 | 可配对／登记 | 肿瘤 ΔT | 正常 ΔN | ΔT−ΔN [95%区间] | ΔT−ΔN > 0、留一范围 |",
         "|---:|---|---:|---:|---:|---:|---|"]
    for k,nm in LABELS.items():
        e0,e1,e2 = [series(s,"B",k,metric) for metric in ("delta_tumor","delta_normal","delta_tumor_minus_normal")]
        t.append(f"| 164 | {nm} | {int(e2.n)}/9 | {num(e0['mean'])} | {num(e1['mean'])} | "
                 f"{num(e2['mean'])} {ci(e2)} | {int(e2.positive)}/{int(e2.n)}，{loo(e2)} |")
    bp = b[b.donor.eq("P005")&b.version.eq(REDUCED)].set_index("method")
    vn = b[b.version.eq(REDUCED)]
    flips = int(vn.delta_tumor_minus_normal_flips_312_vs_164.eq(True).sum())
    near = int(vn.pair_near_zero.sum())
    if f["B_n_common"]:
        last = ("164 版的配对差中，"
                f"非零且绝对值小于 0.01 的有 {near} 个供者×方法位置，换为 312 版后配对差翻向有 {flips} 个。"
                f"P005 的正常 ΔN 为 {num(bp.loc['ucell_signed','delta_normal'])}（UCell）和 "
                f"{num(bp.loc['bcs','delta_normal'])}（Beyondcell），配对差为 "
                f"{num(bp.loc['ucell_signed','delta_tumor_minus_normal'])} 和 {num(bp.loc['bcs','delta_tumor_minus_normal'])}。")
    else:
        last = "逐人表保留无法配对的位置和原有肿瘤估计。"
    last += (f" [图 B](../figures/{B_FIG}.pdf) · [逐供者 B及 312 版敏感性](../tables/B_paired_donor_effects.csv) · "
             "[供者留一及区间](../tables/donor_effect_summary.csv) · [身份核查](../tables/author_sample_identity.csv)")
    return za+"\n\n"+"\n\n".join((z2,bstart,"\n".join(t),last))


METHODS_BODY = """### GSE294559 定向同核 RNA–ATAC 与配对正常 PDO

在原六研究周期 RNA 结果可见后，预先登记 GSE294559 九对肿瘤／邻近正常 PDO、GDSC 伊立替康 sig-20898、UCell 2.8.0、Beyondcell 及两个后续比较。相同研究的 H5 和公开 ATAC 片段以作者组织来源、供者、GEX GSM 和 ATAC GSM 对应，在作者文库命名空间内以原生条码连接。原 10x GEM 混池的独立键未公开。配对正常培养物来自同一患者邻近组织，肿瘤与正常的初始扩增培养基按原研究各自使用，第 3–7 天都使用分化培养基。[冻结方案](../protocol.json) · [逐样本作者元数据](../tables/author_sample_identity.csv) · [Yu 等](https://doi.org/10.1002/ijc.70103) · [作者补充方法第 2 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12541563.1/IJC-157-2619-s001.pdf)

同核 A 使用九个肿瘤 H5 原生峰的 hg38 连通区间并集，合并重叠和相接区间，取标准 chr1–22、X、Y、M 以及宽度 20–10,000 bp 之间的开区间，剔除与 Signac 1.14.0 统一 hg38 黑名单相交的峰。BED 坐标为零基、右端不含，在 GRanges 转换起点时加 1。发表的 ATAC 去重片段与共同峰有至少一个碱基重叠时计 1。多峰片段对每个重叠峰最多计 1，对 FRiP 分子计 1。片段记录第 5 列是读段支持数。原生 H5 的 Peak 计数单位是切点，另作技术诊断。保留文件 SHA-256、解压校验及作者条码歧义核查。[作者合并峰代码](https://github.com/zhijunyuu/CRC/blob/185b35adee82c3582cef1b6246aeaf9c79637ff3/scripts/06_single_rds_snATAC.r) · [10x 片段定义](https://www.10xgenomics.com/support/software/cell-ranger-arc/2.0/analysis/fragments-file) · [10x H5 计数定义](https://www.10xgenomics.com/support/software/cell-ranger-arc/2.0/analysis/feature-barcode-matrices)

每位供者在有可用标准染色体片段的作者 RNA 核中计算深度与 FRiP 中位数，对组别设盲。深度至少为 500 或本供者中位数的 10% 中较大者，FRiP 至少为本供者中位数的一半。记录各核的零片段、低深度、低 FRiP 及其他保留或排除原因。以已校正片段两端计算 GENCODE v44 蛋白编码转录起始位点 ±50 bp 相对双侧 900–1000 bp 的富集，以长度 147–293 bp 与低于 147 bp 的片段比计算核小体信号。原作者逐核 ATAC 质控标记未见于公开表。这些辅助指标、线粒体片段和各染色体模体计数份额用于技术核查。[质控与背景方法](https://greenleaflab.github.io/chromVAR/articles/Introduction.html) · [数据及片段回执](../tables/atac_source_receipts.csv)

使用 UCSC hg38.2bit 提取共同峰序列，校验官方参考摘要并独立抽查跨染色体 BED 坐标。按全部峰 A/C/G/T 碱基频率构建扫描背景，在双链以 motifmatchr 1.26.0 和阈值 5×10⁻⁵ 扫描 JASPAR 人 E2F1 MA0024.3。按供者在质控合格核和有覆盖、GC 有限的峰中，用 chromVAR 1.26.0 按 GC 和覆盖匹配 100 个背景抽样，种子为 2089800 加供者顺序号（P001 为 2089801）。程序输出偏差校正 Z 分数、背景落峰索引和每峰期望计数。P001 的入峰和读出分别用独立区间求交和背景偏差公式抽查。[JASPAR MA0024.3](https://jaspar.elixir.no/matrix/MA0024.3/) · [chromVAR](https://greenleaflab.github.io/chromVAR/articles/Introduction.html) · [运行环境](../checks/R_atac_runtime.json)

同核 A 保留每法的原 S/R。每法先在两种结局都有限、ATAC 质控合格的核中，取每组 RNA UMI 和 ATAC 唯一片段的 log1p 深度 5%–95% 区间交集。在原始、完整病例及最终支持的两尾各需至少 100 核。联合深度五分位箱含两组时计为混合箱，两尾至少各 100 核且比例均 ≥0.5；两协变量各至少四个取值。设计需满秩，标准化条件数不超过 10⁸，组别残差方差占比至少 0.05，各组结局方差超过 10⁻¹²。最终以同一批核和同一项设计分别拟合 164 基因周期 RNA 与 ATAC 模体 Z。模型含组别指标、RNA 深度和 ATAC 深度的三自由度自然样条。另保留原 RNA M1、最终支持核的 RNA M1 和未经深度调整的同核差，用于区分选择的核与第二项深度调整。队列内方向条件要求两法共同可估至少六位、两法 ATAC 均值和所有留一均值均为正、各法多数 ATAC 与 RNA 为正且 RNA 均值为正。[原模型门槛](../../cross_cancer_state_refinement_20261110/support_lib.R) · [联合模型和逐核证据](../scripts/joint_A.R)

配对 B 按正常 H5 的正 RNA 深度整数 UMI 核和固定基因覆盖独立资格核验。原签名每臂至少 200 个唯一匹配基因，单核总共检出至少 50 个签名基因。沿用 UCell 两臂公式与 Beyondcell 的签名计算，单独在每份正常 PDO 自身的有限分数中取严格 Q25、Q75，要求至少 400 个有限分数、至少四个取值及严格两尾各至少 100 核。按前述原 RNA M1 拟合完整覆盖的 164 和 312 基因程序。肿瘤侧复用已核验的原 M1，以供者配对计算 ΔT−ΔN。两项分析均等权汇总供者，三位及以上给出逐人留一，至少六位时固定种子 208982026 用 20,000 次供者 bootstrap 计算描述性 95% 百分位区间。配对内两个培养物按同一供者重抽，两种评分法在共同供者中的重抽索引相同。[正常资格与基因覆盖](../tables/normal_fixed_coverage.csv) · [P001 独立拟合](../checks/P001_normal_M1_independent.csv) · [旧肿瘤逐单位 M1](../../r3_cycle_overlap_and_controls_20261120/tables/r3_cycle_unit_pairs.csv)
""".replace("混合箱，两尾至少各 100 核且比例均 ≥0.5；两协变量各至少四个取值。","混合箱。两尾至少各 100 核且比例均 ≥0.5，两协变量各至少四个取值。")


def discussion(f):
    k = f["A_conclusion"]
    start = {
        "DIRECTION_SUPPORTED_IN_CRC":"在这批结直肠肿瘤 PDO 的相同细胞核中，较高的周期 RNA 伴随 E2F 样序列所在区间更开放。这个方向经两项测序深度校正后仍可见。",
        "NO_CONSISTENT_ATAC_DIRECTION":"同核模型保留了可估的供者差异，E2F 样位点开放在两种评分方法间未呈现预定的一致方向。",
        "HOLD_INSUFFICIENT_COMMON_DONORS":"同核比较的共同可估人数尚不足以判断队列层面的 E2F 样位点开放方向。",
    }[k]
    second = ("ATAC 提供独立于 RNA 计数的测量，比较仍使用 RNA 产生的原分组并受同一核的周期、组成和技术条件影响。"
              "序列匹配的 chromVAR Z 衡量共同峰内 E2F 样位点的开放差。特定 E2F1 蛋白的结合和转录因果关系需要独立测量。"
              " [JASPAR 模体](https://jaspar.elixir.no/matrix/MA0024.3/) · [染色质统计](https://greenleaflab.github.io/chromVAR/articles/Introduction.html)")
    if f["B_n_joint_positive_both_tissues_both_methods"]>=2:
        br = "邻近正常来源的培养物同样出现伊立替康相对签名与细胞周期的联系。两侧的组别由各自的分数范围决定，配对差比较的是培养物内周期差的幅度。"
    else:
        br = "两侧的组别由各自的分数范围决定，配对差比较的是培养物内周期差的幅度。"
    br += ("扩增培养基和细胞组成均可能影响周期差的幅度。当前配对规模支持较窄的队列内描述，"
           "肿瘤特异性、组织等效与实际伊立替康反应的判断需要专门的测量。"
           " [作者培养方法](https://pmc-oa-opendata.s3.amazonaws.com/PMC12541563.1/IJC-157-2619-s001.pdf) · "
           "[配对逐供者结果](../tables/B_paired_donor_effects.csv)")
    return start+second+"\n\n"+br


CAPTIONS = """## R3 图 A　同核周期 RNA 与 E2F 样区间开放

A、C 是同一位供者的原 RNA M1、最终支持核上的 RNA M1 和 RNA M2。差值为 164 基因平均 log1p(CP10k) 的预测 S−R。B、D 是同样的最终支持核中，实际片段在固定 hg38 共同峰的 MA0024.3 模体 chromVAR Z 的 S−R。两法分别使用原有分组。右侧给出原 RNA 模型与联合模型的 S、R 核数。菱形表示可配对供者等权均值，至少六位时横线为 20,000 次供者 bootstrap 的描述性 95% 区间。P005 以浅色横带标识，纵向带标识 RNA 绝对差小于 0.01 的范围。HOLD 行保留证据缺口。 [供者图](../figures/R3_A_same_nucleus_irinotecan.pdf) · [图源](../figures/R3_A_same_nucleus_irinotecan_source.csv)

## R3 图 B　同一供者肿瘤与邻近正常培养物的 RNA 周期差

A、C 展示每位供者 164 基因周期差，圆点为肿瘤 ΔT，三角为正常 ΔN。线连接同一位供者有两侧估计的点。B、D 的方点为 ΔT−ΔN。两侧分别保留原 RNA 深度支持集，右侧给出每一侧用于拟合的 S、R 分母。菱形为可配对供者的等权均值，横线为至少六位时按供者配对重抽得到的描述性 95% 区间。纵向浅色带表示绝对差小于 0.01，横带标出 P005。图源同时含 312 基因敏感性结果。 [供者图](../figures/R3_B_tumour_normal_irinotecan.pdf) · [图源](../figures/R3_B_tumour_normal_irinotecan_source.csv)
"""


def write_conclusion(a,s,f):
    main = ("主文保留六项培养队列的伊立替康周期 RNA 关联，并可报告同批肿瘤核的染色质方向支持，"
            "最大的未决问题是这种相对分组能否在独立伊立替康用药实验中预测实测反应。")
    if f["A_conclusion"]!="DIRECTION_SUPPORTED_IN_CRC":
        main = ("主文可写六项培养队列的伊立替康周期 RNA 关联"
                +("并报告配对正常培养物的方向" if f["B_n_common"] else "")+
                "，最大的未决问题是独立用药测量能否证实这项分组与实际反应相关。")
    p = a[a.donor.eq("P005")].set_index("method")
    v = [p.loc[m] for m in METHODS]
    exception = (f"P005 的同核 RNA 差为 {num(v[0].same_RNA_M2)} 和 {num(v[1].same_RNA_M2)}，"
                 f"对应的 E2F 样位点开放差为 {num(v[0].same_ATAC_Z_M2)} 和 {num(v[1].same_ATAC_Z_M2)}。 "
                 "[P005 逐法结果](tables/P005_exception.csv)") if all(i.joint_model_estimable for i in v) else ""
    out = ["# 伊立替康 R3 补充复核",a_sentence(f),b_sentence(f,s),main,"## 文章安排",
           a_summary(f),"A 图保留全部九位登记供者、原 RNA 水平及最终共同支持分母。"
           "B 图展示 164 版同供者肿瘤与邻近正常培养物。312 版、留一、技术质控和近零例外随图源与补充表交付。"
           "周期差属于同培养物内的相对签名组差。肿瘤与正常扩增培养基、细胞组成和小分母限制培养物间比较。"
           "历史六药×四程序 0/24、后续非周期候选 0/9 以及 R4 完整 159 基因图 2 沿用原判定。",
           exception,negative_atac(a),
           "## 可回看材料",
           "- [A 供者表](tables/A_donor_effects.csv) · [图 A](figures/"+A_FIG+".pdf)\n"
           "- [B 配对表](tables/B_paired_donor_effects.csv) · [图 B](figures/"+B_FIG+".pdf)\n"
           "- [P005 原位点与配对例外](tables/P005_exception.csv)\n"
           "- [按方法汇总、区间及留一](tables/donor_effect_summary.csv)\n"
           "- [修订 Results](manuscript/Results.md) · [Methods](manuscript/Methods.md) · "
           "[Discussion](manuscript/Discussion.md) · [图注](manuscript/图注.md)\n"
           "- [SQLite 与查询例](queries/README.md) · [复跑指令](README.md)"]
    (TASK/"一页结论.md").write_text("\n\n".join(filter(None,out))+"\n",encoding="utf-8")


def main():
    frozen()
    PAPER.mkdir(exist_ok=True)
    a,b,s = (read(p) for p in (A,B,SUMMARY))
    f = load(FINDINGS)
    res = historical("Results.md")
    x = res.index("\n## R4 ")
    prior = ("原 24 项药物×程序的跨研究筛选中 0/24 通过全部门槛，后续增量非周期候选中 0/9 通过。"
             "本轮两项均为既有 RNA 结果之后的队列内定向探索。"
             " [既有筛选及其适用范围](../../cross_cancer_state_refinement_20261110/结论与下一步.md)")
    result = res[:x].rstrip()+"\n\n"+r3_results(a,b,s,f)+"\n\n"+prior+"\n"+res[x:]
    method = historical("Methods.md").replace("本轮新增 CRC 只做逐供者描述，没有新增检验、q 值或置信区间。",
                           "图 1 的六研究比较按供者描述。")
    y = method.index("\n## R4 ")
    method = method[:y].rstrip()+"\n\n"+METHODS_BODY.rstrip()+"\n"+method[y:]
    disc = historical("Discussion.md")
    y = disc.index("\n奥沙利铂图 2")
    disc = disc[:y].rstrip()+"\n\n"+discussion(f)+"\n"+disc[y:]
    docs = {"Results.md":result,"Methods.md":method,"Discussion.md":disc,
            "图注.md":historical("图注.md").rstrip()+"\n\n"+CAPTIONS}
    for k,v in docs.items():
        (PAPER/k).write_text(v.rstrip()+"\n",encoding="utf-8")
    write_conclusion(a,s,f)
    event("R3_author_draft","complete","R3 results and methods for A and B with original R4 and historical gates",
          ("scientific-writing",))
    print("AUTHOR_REVIEW_DRAFT",f["A_conclusion"],f["A_n_common"],f["B_n_common"])


if __name__=="__main__":
    main()
