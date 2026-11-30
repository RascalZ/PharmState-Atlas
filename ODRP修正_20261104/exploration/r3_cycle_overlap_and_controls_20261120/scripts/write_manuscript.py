"""Revise the accepted author draft using the paired and background result tables."""
import re

from common import *
from summarize_pairs import DONORS,SUMMARY
from evaluate_controls import SUMMARY as BACKGROUND

OLD = SNAPSHOT/"manuscript"
LANG = {"sig-21304":"厄洛替尼","sig-20898":"伊立替康","sig-21426":"奥沙利铂"}
NAMES = {
    PDAC:"Krieger PDAC PDO",GBM:"GSE173278 GBM 外植体",HCMI:"GSE297148 HCMI PDO",
    "GSE185214":"GSE185214 GBM 类器官","GSE214295":"GSE214295 胰胆管混合 PDO",CRC:"GSE294559 CRC PDO",
}
METHOD = {"ucell_signed":"UCell","bcs":"Beyondcell"}


def num(x,digits=4):
    return "—" if pd.isna(x) else f"{x:+.{digits}f}".replace("-","−")


def relocate(text):
    """Keep references to unchanged parts of the previous delivery working."""
    def one(m):
        source = m.group(1)
        if source.startswith(("#","https://","http://")):
            return m.group(0)
        p,sep,anchor = source.partition("#")
        return "]("+Path(os.path.relpath((OLD/p).resolve(),PAPER)).as_posix()+sep+anchor+")"
    return re.sub(r"\]\(([^)]+)\)",one,text)


def before(a,b):
    return a[:a.index(b)]


def after(a,b):
    return a[a.index(b):]


def pair_table(summary):
    out = ["| 研究 | 签名 | UCell | Beyondcell |","|---|---|---|---|"]
    for ds in STUDIES:
        for key,name in LANG.items():
            data = []
            for m in METHODS:
                a = summary.loc[ds,key,m]
                denom = f"{int(a.paired)}/{int(a.registered)}"
                if a.paired==0:
                    data.append(f"{denom}，不可估")
                else:
                    means = f"{num(a.mean_312_paired)} → {num(a.mean_164_paired)}"
                    signs = f"同向 {int(a.expected_312)} → {int(a.expected_164)}"
                    data.append(f"{denom}，{means}，{signs}")
            out.append("| "+" | ".join([NAMES[ds],name,*data])+" |")
    return "\n".join(out)


def bg_table(bg):
    if bg.n_valid.sum()==0:
        return "背景对照按冻结的匹配质量门槛暂停，同队列的版本配对已完成。 [实际匹配质量](../tables/background_quality_summary.csv)"
    table = ["| CRC 比较 | 实际 S−R | 定向背景中位数 [最小, 最大] | 达到实际／可估 | 实际 S−R 留一范围 |",
             "|---|---:|---:|---:|---:|"]
    for s,title in LANG.items():
        for m in METHODS:
            a = bg.loc[CRC,s,m]
            ran = f"{num(a.background_median_oriented)} [{num(a.background_min_oriented)}, {num(a.background_max_oriented)}]"
            loo = f"[{num(a.loo_actual_signed_min)}, {num(a.loo_actual_signed_max)}]"
            count = f"{int(a.n_reaches_actual)}/{int(a.n_valid)}" if a.n_valid else "HOLD"
            table.append(f"| {title} · {METHOD[m]} | {num(a.actual_signed)} | {ran} | {count} | {loo} |")
    return "\n".join(table)


def results_r3(d,s,b):
    receipt = load(CHECK/"six_study_pairing.json")
    max_row = s.loc[s.absolute_study_mean_change.idxmax()]
    key = max_row.name
    reports = [
        "## R3 固定签名的周期表达差及其对基因重叠的敏感性",
        "沿用三个既定签名的相对 S/R 分组，在测序深度可比的细胞或核中比较周期表达。对照图 A–C 使用两版均合格的同一培养单位，"
        f"六项研究共有 {receipt['donor_paired']}/{receipt['donor_planned']} 个供者×签名×方法位置可配对。"
        f"实际可配对的 {receipt['unit_paired']} 个单位×签名×方法位置使用完全相同的支持对象和深度设计。"
        "Krieger 与 GSE173278 补算的 164 基因版均沿用原资格，GSE173278 的 26 个不足 400 个细胞的培养单位继续不可估。"
        "各列给出可配对／登记供者、两版供者均值和符合先导方向的人数。周期差单位为平均 log1p(CP10k)。"
        " [对照图](../figures/R3_cycle_comparison.pdf) · [逐供者与不可估原因](../tables/r3_cycle_donor_pairs.csv)",
        pair_table(s),
        "伊立替康在六项研究中，两种方法的两版研究内均值均为正。CRC 的 P005 在接近零处翻向，164 版两法各为 8/9 位正向。"
        "厄洛替尼在五项有估计的研究中，两法可配对供者均为负向，GSE185214 则两法均 0/4 可估。"
        "奥沙利铂在 GSE185214 的配对供者只有 UCell 2/4、Beyondcell 1/4，HCMI 0073 的 UCell 换版后近零翻向，CRC P005 两法在两版均为负。"
        " [按研究汇总及留一范围](../tables/r3_cycle_study_summary.csv)",
        f"在 {int(d.version_flip.sum())} 个翻向的供者×签名×方法位置中，CRC P005 的伊立替康 UCell 从 +0.0025 变为 −0.0021，"
        "Beyondcell 从 +0.0018 变为 −0.0040。HCMI 0073 的奥沙利铂 UCell 从 +0.0023 变为 −0.0034。"
        f"按同一批供者比较，研究内均值变化最大的是 {NAMES[key[0]]} 的{LANG[key[1]]} {METHOD[key[2]]}，"
        f"从 {num(max_row.mean_312_paired)} 变为 {num(max_row.mean_164_paired)}，绝对变化 {max_row.absolute_study_mean_change:.4f}。"
        "312 个周期基因中有 148 个落入原 11 条签名的并集。三条本药签名与 312 版分别重合 78、25、5 个基因，"
        "厄洛替尼其中 77 个在下臂，伊立替康 25 个都在上臂。 [近零与翻向](../tables/r3_cycle_near_zero_and_flips.csv)"
        " · [固定基因重合](../tables/fixed_gene_overlap.csv)",
        "### CRC 的表达量和检出率匹配对照",
        "在同九位供者、每法原 164 版支持核和深度设计中，重新计算每组替代基因的程序 S−R。"
        "比较时将厄洛替尼的差乘以 −1，伊立替康和奥沙利铂保留原号。下表给出有符号的实际差和按先导方向转换后的背景分布，"
        "以及每次剔除一位供者后实际差的范围。 [背景图 D–F](../figures/R3_cycle_comparison.pdf)"
        " · [逐供者背景效应与分母](../tables/crc_background_donor_effects.csv)",
        bg_table(b),
    ]
    if b.n_valid.eq(199).all() and b.n_reaches_actual.eq(0).all():
        reports.append("每个药物和方法均有 199 个有效匹配组，达到实际 164 基因差的组数均为 0。"
                       "九次剔除一位供者后，六项比较仍各为 0/199。普通基因也常呈先导方向，差值弱于实际周期基因。"
                       "此参照只在 CRC 核中开展，匹配覆盖表达量与检出率。 [实际匹配质量](../tables/background_quality_summary.csv)"
                       " · [背景逐组与留一结果](../tables/crc_background_loo.csv)")
    reports.append("首轮 0/24 与后续非周期候选 0/9 的原判断沿用。上述三签名描述是对同一 RNA 上评分分组及周期表达关系的探索性检查。"
                   "5-FU 的深度步骤与机制性扩展继续由原补充证据限定。")
    return "\n\n".join(reports)+"\n\n"


METHOD_ADDITION = """### 去签名输入及 CRC 匹配背景

在既有结果可见后增补 312 与 164 基因周期程序的配对检查。由完整固定周期表删去原 11 条签名的基因并集，得到 164 基因版。原评分和严格 S/R 标签沿用，固定读取原数据表中的两版周期均值。Krieger 和 GSE173278 先按归档的支持索引、样条和原效应复现 312 版，再显式拟合缺失的 164 基因周期 M1。其余四研究核对完整病例、两组支持对象及样条设计后复用归档效应。配对按单位和方法进行，保留各版原估计。若两个可估支持集有差异，在交集重新施行已有支持数量、混合深度箱、方差和设计可估门槛后，使用同一自然样条设计比较两个结局。各供者先对共有单位等权，再在研究内对配对供者等权。报告差值 `164−312`、绝对差、翻向及非零绝对效应小于 0.01。至少三位可配对供者时，每次剔除一位并重算等权均值。[冻结口径](../protocol.json) · [逐单位证据](../tables/r3_cycle_unit_pairs.csv)

CRC 的背景匹配以九份 GSE294559 原生基因表达整数 UMI 文件为来源。按每核全部 Gene Expression 计数做总量归一化和 log1p 后，逐供者、逐基因计算全核平均表达与非零检出率，再对九位供者等权。基因池限于九份文件均可唯一映射的 RNA 基因，排除 312 个固定周期基因与全部 11 条签名输入。按基因在总队列是否有检出分层。距目标最近的池由研究等权表达和检出率的标准化距离加各供者检出率差（尺度 0.08）定义。使用 PCG64 种子 20261120，以随机顺序访问 164 个目标槽位，在每次最近 20 个尚未使用的候选中等概率取一个。接受首次达到预定数量和匹配质量的 199 个不同集合，每个集合内无重复。单组的绝对标准化均值差须 ≤0.25，任一供者的检出率均值差须 ≤0.08。集合总体按预定中位数和第 95 百分位门槛复核。匹配阶段仅使用原生表达和检出分布。表达水平匹配的思路参考 Seurat 文档，本分析另对检出率匹配并使用固定 M1 程序对照。[匹配方案及门槛](../protocol.json) · [原匹配实现](../../database_research_24h_20261119/scripts/match_references.py) · [Seurat AddModuleScore](https://satijalab.org/seurat/reference/addmodulescore)

同一个背景组用于所有九位供者、三条签名和两种方法。每个供者和方法固定真实 164 版的支持核、组标签和设计矩阵，仅将程序均值换成对应背景基因的平均 log1p(CP10k)。固定设计的 G 系数由去除样条和截距后的 G 残差权重求得。背景程序两尾部必须有限且方差大于 10⁻¹²。比较统计量为支持不变的九位供者系数等权平均，乘以先导方向（厄洛替尼 −1，其余 +1）。统计达到或超过实际值的有效组数。对每个供者留一的比较使用同一组完整背景集。输出为描述性抽样参照。全部实际 164 效应从计数回算，P001 第一组背景另由稠密计数算各核均值后以 R 普通最小二乘独立复核。[逐供者回算回执](../checks/crc_observed_164_replay.csv) · [P001 独立核验](../checks/P001_BG001_independent.csv)

"""

CAPTION = """## R3 对照图 两版周期差及 CRC 匹配背景

**A–C** 依次为厄洛替尼 CTRP、伊立替康 GDSC 和奥沙利铂 CTRP。细线连接同一供者的 312 和 164 基因版效应。粗线连接研究内等权均值，空心圆为 312 版，实心菱形为 164 版。蓝色在上表示 UCell，橙色在下表示 Beyondcell。右侧为两版可配对／登记供者数，0 显示无可估配对。阴影为绝对值小于 0.01。两版使用同一资格培养单位和深度支持对象。GSE214295 为胰胆管混合来源 PDO（2 位胰腺导管腺癌〔PDAC〕、1 位胆管癌，逐 PDO 组织学待核）。

**D–F** 显示 CRC 九位供者的实际 164 基因版模型系数和匹配背景。为使较大的值朝先导方向，厄洛替尼以 −(S−R) 表示，伊立替康、奥沙利铂以 S−R 表示。每个浅色点为一个匹配基因集合的供者均值，纵向散开仅为减少点重叠。横线为背景最小到最大，短竖线为中位数，实心菱形为实际周期集合。数字为达到实际值的组数／可估组数。两法复用同九位供者。横轴单位均为平均 log1p(CP10k)。[对照图](../figures/R3_cycle_comparison.pdf) · [两版配对图源](../tables/r3_cycle_study_summary.csv) · [背景图源](../tables/crc_background_draw_effects.csv)
"""


def write_text(p,s):
    p.write_text(s,encoding="utf-8",newline="\n")


def main():
    frozen()
    PAPER.mkdir(exist_ok=True)
    d = read(DONORS)
    s = read(SUMMARY).set_index(SKEY,verify_integrity=True)
    b = read(BACKGROUND).set_index(SKEY,verify_integrity=True)
    original = relocate((OLD/"Results.md").read_text(encoding="utf-8"))
    r4 = after(original,"## R4 ")
    r4 += ("\nCRC 的九份原生 RNA 矩阵均覆盖 EMT 194/194 和缺氧 190/190。凋亡覆盖均为 158/159，缺 GPX1。"
           "该队列的完整 159 基因共低终点为 0/9 位满足覆盖，方向仍不可判定。 "
           "[CRC 固定基因覆盖](../tables/crc_fixed_r4_gene_coverage.csv)\n")
    write_text(PAPER/"Results.md",before(original,"## R3 ")+results_r3(d,s,b)+r4)
    old_methods = relocate((OLD/"Methods.md").read_text(encoding="utf-8"))
    write_text(PAPER/"Methods.md",before(old_methods,"## R4 ")+METHOD_ADDITION+after(old_methods,"## R4 "))
    old_discussion = relocate((OLD/"Discussion.md").read_text(encoding="utf-8"))
    blocks = old_discussion.strip().split("\n\n")
    blocks[1] = (
        "伊立替康的周期关联在六项研究中的可评范围最广，两种评分法的两版研究内均值均为正。CRC 的 P005 在去签名输入后"
        "发生两法的近零翻向。厄洛替尼在五项可评研究的每位配对供者中均为负，且在 CRC 的平均幅度远超匹配背景。"
        "其缩减版的均值在 CRC 降幅最大，GSE185214 仍无可估厄洛替尼位置。奥沙利铂在 HCMI 0073 有近零翻向，"
        "在 CRC P005 为负，在 GSE185214 只有一到两位可配对供者。跨队列叙述限于这些培养体系和可比组。"
        " [逐供者周期比较](../tables/r3_cycle_donor_pairs.csv)")
    if b.n_valid.eq(199).all():
        n = b.n_reaches_actual.unique()
        if len(n)==1 and n[0]==0:
            blocks.insert(2, "CRC 的六项真实 164 基因差均大于 199 组匹配背景，留一供者后这个排序仍保持。"
                          "这些背景组本身多呈先导方向，表明相对分组同时选择了更广泛的 RNA 表达差别。"
                          "表达和检出率相似的普通基因在这个队列中还不足以给出同等幅度。"
                          "匹配未固定基因间共表达或完整细胞状态，许多背景集合也可共享基因，"
                          "所以 0/199 只是这套背景参照中的计数。"
                          " [CRC 匹配结果](../tables/crc_background_summary.csv)")
    blocks.append("CRC 的完整 159 基因凋亡表缺 GPX1 共 0/9 可满足覆盖，故该来源的完整共低方向继续待定。"
                  "胰腺模型的 R4 比例沿用原证据。 [CRC 基因覆盖](../tables/crc_fixed_r4_gene_coverage.csv)")
    write_text(PAPER/"Discussion.md","\n\n".join(blocks)+"\n")
    old_caption = relocate((OLD/"图注.md").read_text(encoding="utf-8"))
    write_text(PAPER/"图注.md",old_caption.rstrip()+"\n\n"+CAPTION)
    event("author_review_draft","complete","R3 results, methods, discussion and caption bound to new data with old evidence retained",("scientific-writing",))
    print("AUTHOR_DRAFT",len(d),len(b))


if __name__=="__main__":
    main()
