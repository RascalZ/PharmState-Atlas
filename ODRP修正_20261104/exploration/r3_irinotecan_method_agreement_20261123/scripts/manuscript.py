"""Chinese author-review R3 manuscript and one-page decision sheet from locked figure/table sources."""
from agreement import *
from figures import set_style,plt,INK,GRAY
from textwrap import wrap

SHORT=dict(zip(STUDIES,["Krieger 胰腺 PDO","GSE173278 脑瘤外植体","HCMI 胰腺 PDO","GSE185214 脑瘤类器官","GSE214295 胰胆管 PDO","GSE294559 结直肠肿瘤 PDO"]))
CN={"both":"两法都选中","ucell_only":"仅 UCell","bcs_only":"仅 Beyondcell","original_ucell":"原 UCell","original_bcs":"原 Beyondcell"}
def table(header,rows):
    return "\n".join(["| "+" | ".join(header)+" |","| "+" | ".join(["---"]*len(header))+" |",*["| "+" | ".join(str(i) for i in row)+" |" for row in rows]])
def small(x):return signed(x,4)
def main():
    f=read(FIG/"donor_figure_source.csv")
    sm=read(TAB/"study_summary.csv");s=sm[sm.scope.eq("own")&sm.outcome.eq("effect164")].set_index(["dataset_id","comparison"])
    ca=read(FIG/"CRC_ATAC_source.csv");new=ca[ca.comparison.eq("both")].set_index("donor")
    pair=read(TAB/"rank_depth_matched_studies.csv")
    validated=read(CHK/"independent_P001_JK152.csv");orig=read(CHK/"original_coefficient_replay.csv")
    one=[];studyrows=[];oldrows=[]
    for st in STUDIES:
        r=s.loc[(st,"both")]
        line=[SHORT[st],str(int(r.registered_donors))]
        od=[SHORT[st]]
        for c in COMPS:
            v=s.loc[(st,c)]
            line.append((f"{int(v.positive)}/{int(v.n_donors)}，{small(v['mean'])}" if v.n_donors else "0 可评"))
        one.append(line)
        for c in ("original_ucell","original_bcs"):
            v=s.loc[(st,c)];od.append(f"{int(v.positive)}/{int(v.n_donors)}，{small(v['mean'])}")
        oldrows.append(od)
        for c in COMPS:
            v=s.loc[(st,c)]
            desc=f"[{small(v.ci_low)}, {small(v.ci_high)}]" if v.n_donors>=6 else "—"
            loo=f"{small(v.loo_min)} 至 {small(v.loo_max)}" if v.n_donors>=3 else "—"
            ran=f"{small(v['min'])} 至 {small(v['max'])}" if v.n_donors else "—"
            studyrows.append([SHORT[st],CN[c],f"{v.n_donors}/{v.registered_donors}",f"{v.positive}" if v.n_donors else "—",
                 f"{v.S:,}/{v.R:,}" if v.n_donors else "—",small(v["mean"]) if v.n_donors else "—",ran,desc,loo])
    total_table=table(["研究与培养模型","登记供者","两法都选中","仅 UCell","仅 Beyondcell"],one)
    studytable=table(["研究","分组","可评/登记","正向人数","入模高/低","供者均值","供者范围","描述性 95% 区间","留一均值范围"],studyrows)
    oldtable=table(["研究与培养模型","原 UCell","原 Beyondcell"],oldrows)
    prolog="""R2 的两种评分方法给同一培养物内的细胞或核排序。它们选中的高、低两端只部分重合。R3 先问原分组反复对应怎样的表达状态，再问双方都选中、或只有一方把细胞排到两端时，这个状态差还有多大。"""
    res=f"""# R3 Results｜伊立替康分组与周期 RNA

{prolog}

## 六项研究的原分组、同核染色质与配对正常结果

六项研究登记了 83 个培养单位、42 个研究内供者位置。原 UCell、Beyondcell 在相同的 50 个培养单位、38 位供者中可评。去除全部 11 条签名输入所含周期基因、保留 164 基因读数，两法各 37/38 位供者的高分组周期 RNA 更高。下表每格给出正向/可评供者数及研究内供者等权均值，单位为基因平均 log1p(CP10k)。结直肠肿瘤 P005 的原差为 −0.0021 和 −0.0040。[原供者分母及效应](../../r3_cycle_overlap_and_controls_20261120/tables/r3_cycle_donor_pairs.csv) · [逐项证据与行键](../tables/prior_evidence_keys.csv)

{oldtable}

结直肠肿瘤 PDO 提供了同一细胞核的第二种测量。在各法原分组内，联合校正 RNA 和 ATAC 深度后，E2F 样位点开放的高减低差两法各有 8/9 位为正，等权均值为 +0.2093 和 +0.2493 个 chromVAR Z 单位。7/9 位在两种方法下都同时呈正向 RNA 和开放差。P005 的同核 RNA 略负、接近零，开放差为正。P008 的 RNA 为正，开放差为 −0.0171 和 −0.0259。相同九位供者的配对邻近正常 PDO 单独评分后，两法各有 9/9 位见正向周期 RNA 差，8/9 位肿瘤和正常两侧都为正。肿瘤减正常的配对差均值分别为 −0.0510、−0.0447。[同核原表](../../r3_irinotecan_crc_multiome_20261120/tables/A_donor_effects.csv) · [配对正常原表](../../r3_irinotecan_crc_multiome_20261120/tables/B_paired_donor_effects.csv)

在既有的结直肠 RNA 背景检验中，各法固定其原 M1 的入模核，按表达量及检出率匹配普通基因。两法各有 0/199 组达到真实周期基因的平均定向差。[RNA 背景检验原表](../../r3_cycle_overlap_and_controls_20261120/tables/crc_background_summary.csv)

## 双方都选中时，六种培养模型仍呈现周期差

83 个单位共有 192,053 个登记细胞或核。57 个单位有原逐细胞标签（185,489 个细胞或核），其中 55 个单位满足两法原分组门槛。26 份小外植体缺合格逐细胞输入，另两份有输入但未达到原资格。两法都有有效分数的 154,289 个细胞或核中，高组交集/并集为 27,354/49,389，低组为 27,586/49,164。UCell 高而 Beyondcell 低为 210 个，UCell 低而 Beyondcell 高为 221 个，均在交叉表单列。数据保留中间、阈值并列、不可分类和未评分四类。[逐单位组员核对](../tables/unit_membership.csv) · [完整交叉表](../tables/label_cross.csv) · [逐研究合计](../tables/study_membership.csv)

以“两法都高”对“两法都低”为主比较，47 个培养单位、35/42 个供者位置满足深度和两端分母门槛。34/35 位为正；六项研究的供者等权均值从 HCMI 的 +0.0687 到脑瘤外植体的 +0.1793。P005 为 −0.0053（高 893、低 744 个核）。全体合格单位共计高 21,912、低 21,940 个细胞或核。以下按研究分别汇总，绝对差小于 0.01 的位置保留正负方向。[逐供者图](../figures/R3_irinotecan_donors.pdf) · [图源](../figures/donor_figure_source.csv)

脑瘤外植体可评的是 JK125、JK126、JK152、JK153 和 JK156，悬浮脑瘤类器官可评的是 8977 和 9057。原标签可观测但两法原分组均不合格的两个单位是 GSM5264675（405 个登记细胞中 394 个有分数）和 8539（1,869 个中 318 个有分数）。[各单位登记量与有效分数](../tables/unit_membership.csv)

{studytable}

## 只有一法排到两端时，四项研究仍有可比供者

限定另一法严格处于中间，仅 UCell 组有 28/42 个供者位置可评，28/28 位为正（高/低 7,633/6,766）。仅 Beyondcell 组有 23/42 个位置可评，22/23 位为正（高/低 6,348/5,967）。例外仍是 P005，−0.0018（566/423）。仅 UCell 的结直肠 P001、P004、P005、P008 均为小幅正差，依次为 +0.0028、+0.0054、+0.0036、+0.0075。仅 Beyondcell 在 Krieger p018 和 HCMI 0073 分别为 +0.0063、+0.0080。两项脑瘤研究的两个单法组均无合格供者，该组还不能判断。结直肠 P003 的仅 Beyondcell 组原有 160/178 个核，进入共同深度范围后为 96/127，高端低于 100。[所有反向、近零与不可估位置](../tables/exceptions_and_HOLD.csv) · [逐单位与阶段分母](../tables/unit_effects.csv)

三项新比较都可评的是四项研究的 23 个培养单位、23 位供者。限定相同单位后，两法都选中/仅 UCell/仅 Beyondcell 的均值在 Krieger（11 位）为 +0.1747/+0.1134/+0.0616，HCMI（3 位）为 +0.0551/+0.0345/+0.0215，胰胆管混合 PDO（1 位）为 +0.2171/+0.0936/+0.0482，结直肠肿瘤 PDO（8 位）为 +0.0814/+0.0247/+0.0437。对同一批入模细胞改用 312 基因读数，三个新比较中有两处供者方向翻转，均为 P005：双方都选中由 +0.0011 变成 164 版的 −0.0053，仅 Beyondcell 由 +0.0026 变成 −0.0018，四个数均接近零。[共同可评培养单位与供者](../tables/common_unit_donors.csv) · [同核两版供者总表](../tables/donor_effects.csv)

## 配平原分数与深度后，部分幅度差缩小

比对各自方法的原分数分位，在双方都选中与仅 UCell 均可估的 28 个单位、与仅 Beyondcell 均可估的 23 个单位内，双方都选中的高端中位分位均更高，低端均更低。结直肠高端在 UCell 的单位中位分位数为 0.906 对 0.826，低端为 0.096 对 0.180；在 Beyondcell 分别为 0.902 对 0.834、0.098 对 0.177。按各自原方法的分数分位和 RNA 深度在两端分别配平后，UCell 比较有 15 个单位、Beyondcell 比较有 13 个单位仍可估。[逐单位两端分位和保留比例](../tables/score_depth_distributions.csv) · [共同单位分位核对](../tables/score_extremity_common_units.csv)

下表每一行的筛选前后都使用相同培养单位与供者，表中为“两法都选中”的周期差减对应单法组的周期差。结直肠的两行均定位到 P001、P004、P005、P007、P008、P009。配平后，双方都选中对仅 UCell 的差值在其中 5/6 位较大，对仅 Beyondcell 在 4/6 位较大。HCMI 的 UCell 幅度差经逐人留一可跨零，胰胆管混合队列只余两位，均值轻微翻向。跨模型幅度排序应限于这些实有的可比资料。[配平分母与原因](../tables/rank_depth_balance.csv) · [配平前后逐供者](../tables/rank_depth_matched_donors.csv)
"""
    mr=[]
    for st in STUDIES:
        for c in COMPS[1:]:
            v=pair[pair.dataset_id.eq(st)&pair.pair.eq(c)&pair.comparison.eq("both_minus_"+c)].set_index("phase")
            if len(v)==0:continue
            p1,p2=v.loc["before"],v.loc["after"]
            mr.append([SHORT[st],CN[c],int(p2.n_donors),small(p1["mean"]),small(p2["mean"]),
                        f"{small(p2['min'])} 至 {small(p2['max'])}"])
    res+="\n"+table(["研究","与之比较的单法组","共同供者","配平前","配平后","配平后逐人范围"],mr)
    res+=f"""

## 结直肠九位供者的联合分组同核复核

九份肿瘤 PDO 均保留足够的原生条码、ATAC 质控和双深度共同支持。两法都高和都低分别有 5,446 个和 5,470 个入模核。对相同的核同时校正两种深度，周期 RNA 和 E2F 样位点开放各有 8/9 位为正，7/9 位两种读数均为正。供者均值分别为 +0.0881 个平均 log1p(CP10k) 和 +0.2739 个 chromVAR Z 单位。P005 的 RNA 为 −0.0044，开放为 +0.1397（783/632）；P008 的 RNA 为 +0.0775，开放为 −0.0419（592/571）。[同核补图](../figures/S_CRC_same_nucleus.pdf) · [逐供者与实际核数](../figures/CRC_ATAC_source.csv) · [质控各层分母](../tables/ATAC_retention.csv)

按同一位供者同步重抽，周期 RNA 均值的描述性 95% 区间为 +0.0488 至 +0.1283，开放为 +0.1578 至 +0.3826。逐位留一后，RNA 均值范围为 +0.0761 至 +0.0997，开放为 +0.2434 至 +0.3134。[同核区间](../tables/ATAC_study_summary.csv) · [同核留一](../tables/ATAC_leave_one_out.csv)

P006 邻近正常 PDO 是唯一有足够同类型高、低组核的供者。其参考推定吸收型上皮结果及 0/36 个位置可估的组成贡献单列补充。GBM 的厄洛替尼区域分析在 4/4 位双区域可评供者的两处取材均见高分组周期 RNA 较低，作为另一条签名的补充。胰腺 ICM–DMSO 分支中，3/4 位有共同深度和周期范围的供者在两种培养条件下均见奥沙利铂高分组三程序共低比例较高，列入 R4 补充。[P006 补充](补充_P006.md) · [厄洛替尼区域原表](../../branch_gbm_erlotinib_regions_20261123/tables/donor_region_pairs.csv) · [ICM 配对原表](../../branch_pdac_icm_oxaliplatin_20261123/tables/paired_model_contrasts.csv)
"""
    md(MS/"Results.md",res)
    meth=(V1/"Methods.md").read_text(encoding="utf-8").replace("../../../","../../")
    meth+="""

## 两种原分组的核对与新比较

使用所有培养物的原始标签全表，从研究、供者、培养单位、原文库到原生细胞/核 ID 唯一连接。保留条码后缀与作者文库前缀。先在 GSE294559 P001 和 GSE173278 JK152 的四份培养物核对组员，再扩展至全部单位。独立归档存在时核对逐 ID 标签和连续分数。归档与现行分析共用一张签名表的单位另核其已发布的逐单位分组计数、交集、并集与 Jaccard。原分组资格为每法至少 400 个有效分数、4 个不同值、高低两端各至少 100 个。保留六种标签，确认中间标签的分数严格位于本方法两个原阈值之间。旧 M1 实际名单、权重和系数用于复核原差。[核对与冻结方案](../protocol.json) · [原系数重放](../checks/original_coefficient_replay.csv)

三个预设比较依次是 UCell 与 Beyondcell 同高对同低，UCell 高对低且 Beyondcell 均为中间，及 Beyondcell 高对低且 UCell 均为中间。第一项为主比较。两法相反方向的核分别计数。逐单位封存分组交叉计数、质控、深度范围、分数分位、批次内合格 ID 和门槛，随后估计新组的效应。缺原输入的 26 个单位保留登记细胞数，其交并集与各标签数记为未知；可观测但没有成员的格子记为 0。[标签核对](../tables/label_cross.csv) · [封存的支持条件](../tables/support_gates.csv)

## 培养物内拟合、共同供者与分数匹配

培养物内以 164 基因平均 log1p(CP10k) 为因变量，以高低组指标和 log1p(总 RNA UMI) 的三自由度自然样条为自变量。深度分位数按 R type 7 计算，保留两尾第 5–95 百分位闭区间交集。除每端至少 100 外，深度至少四个不同值，合并深度五分位箱中两组均出现的箱须覆盖每端至少 100 个且至少一半。设计须满秩，缩放条件数不超过 10⁸，组别指标对深度残差的方差比例至少 0.05，两端结局方差均大于 10⁻¹²。312 基因敏感性使用 164 版相同的 ID、组别与设计矩阵。小于 0.01 的绝对 RNA 差标记为近零并保留符号。ATAC 开放按 chromVAR Z 报实际差值。[模型和受阻单位](../tables/unit_effects.csv)

供者内对合格培养单位等权，研究内对供者等权。各比较报告自己的可评单位，并按两两或三项共同可评单位重算。当至少 6 位供者可评时，按供者整块重抽 20,000 次，取均值分布第 2.5 与 97.5 百分位。使用同一研究内共享的供者身份随机序列，对每个子集保留其合格供者，直到达到该子集人数；共同子集的多个估计每次抽取相同供者。随机种子为 208982026。至少 3 位供者时逐位留一，较小分母保留逐人值及范围。两法共享原始测量，核数用于说明估计有多少数据支持。[研究内区间](../tables/study_summary.csv) · [逐人留一](../tables/leave_one_donor_out.csv)

在原单位每个方法的全部有效分数上取平均秩除以有效分数个数。按高、低端分别比较共同可评单位中的分位与深度。在各组既有 M1 支持内，每一高低端取双方都选中与对应单法组的锚定方法分位第 5–95 百分位交集，深度同时取四端第 5–95 百分位交集。按各端合并样本的分数与深度五分位形成 5×5 箱；每箱从两类各取较小组的数量，按单位、方法、端别与原生细胞 ID 生成的 SHA256 排序确定成员。匹配后各端锚定分位和深度的标准化均值差绝对值须 ≤0.10，同时在固定名单上复核两端规模、混合箱和 M1 数值条件。筛选前后的幅度均以相同培养单位计算。[匹配核与细胞](../support/matched_rank_depth_cells.csv.gz) · [匹配后模型](../tables/rank_depth_matched_effects.csv)

结直肠联合分组的 ATAC 复核从每份培养物的整套原生 GEX 轴出发，逐条核对文库、条码、RNA UMI、原 ATAC 质控、片段计数和有限的固定模体 Z。分子计数来自作者公开去重片段在共同 hg38 峰上的重新计数；H5 峰矩阵记录切点。联合模型在原 M2 接口中将第二个深度协变量明确设为 log1p(可用 ATAC 片段)。对 RNA 与 ATAC 深度分别取两端第 5–95 百分位交集，检验 5×5 联合混合箱，保留同一批核、同一组别和两套深度样条，分别估计周期 RNA 与 MA0024.3 开放差。[联合模型和分母](../tables/ATAC_effects.csv) · [前版片段与模体方案](../../r3_irinotecan_crc_multiome_20261120/protocol.json)
"""
    md(MS/"Methods.md",meth)
    disc="""# R3 Discussion

相同的伊立替康表达签名在六项患者来源培养研究中反复区分出周期 RNA 较高的细胞。限制到 UCell 与 Beyondcell 都排到两端的成员后，这一关联仍见于六种研究/模型的 34/35 位可评供者。在有足够单法组分母的四项研究中，只有一个方法判为高低时也常见正差。两项脑瘤研究在这一层缺可比细胞，无法判断关联能否延伸到单法组。Krieger 和结直肠主比较在逐人留一后仍为正；其余研究分母较小，逐供者值给出可支持的幅度范围。[研究内汇总](../tables/study_summary.csv)

双方都选中的高、低端具有更极端的原分数。对齐可评培养物、分数分位和 RNA 深度后，结直肠两种幅度差均缩小，个别供者仍可翻向。HCMI 及混合来源 PDO 的点估计受少数供者影响。更极端的分数、更严格的细胞选择和剩余生物学差异都可能影响所见幅度。匹配只覆盖部分培养物和细胞，各比较的细胞数不能当作独立重复。[配平前后研究结果](../tables/rank_depth_matched_studies.csv)

结直肠同核开放提供共享供者上的另一种测量。P005 的开放差为正而周期 RNA 接近零，P008 的 RNA 为正而开放差略负，说明两种读数可在个别供者分开。固定模体也可由 E2F 家族其他成员识别。邻近正常 PDO 同样呈周期差，两种来源的扩增培养条件和细胞组成影响对组织来源差异的解释。目前只有 P006 的邻近正常吸收型上皮能作类型内探索，全部 36 个位置的组成贡献仍不可估。[同核补图](../figures/S_CRC_same_nucleus.pdf) · [P006 补充](补充_P006.md)

本节是在既有 RNA 结果之后固定的一项描述性比较。历史首轮有 0/24 个签名与程序组合达到既定跨研究门槛，后续非周期候选有 0/9 个达到全部门槛。去除签名输入减少了基因直接重叠，剩余共表达、细胞组成、培养条件和筛选造成的偏差仍可影响结果。结论限于这些培养物内的相对表达状态；药效、药敏或临床获益仍需独立实测终点。[历史证据行键](../tables/prior_evidence_keys.csv)"""
    md(MS/"Discussion.md",disc)
    supp=(V1/"补充_P006.md").read_text(encoding="utf-8").replace("../../../","../../")
    md(MS/"补充_P006.md",supp)
    cap="""# 图注

**主图　伊立替康相对分组的周期 RNA 差。** 每行一位研究内供者。实心菱形为两法都高对都低，实心三角形与方形为单法高对低且另一法均为中间。空心圆及倒三角为原 UCell 与 Beyondcell 结果。横轴为培养物内校正 RNA 深度后的 164 基因平均 log1p(CP10k) 高减低差，供者内各合格培养物等权。右侧每格给出该供者在该比较中实际入模的高/低细胞或核总数。横线代表无合格培养单位，原因及支持区间内仍存在的成员数列入单位表。绿色带表示绝对差小于 0.01。浅橙行标出 P005 和 P008。[主图 PDF](../figures/R3_irinotecan_donors.pdf) · [图源](../figures/donor_figure_source.csv) · [受阻分母](../tables/support_gates.csv)

**补图　结直肠肿瘤同核 RNA 与 E2F 样位点开放。** 同一行对应同一位供者，左为 164 基因平均 log1p(CP10k)，右为固定 E2F1 MA0024.3 模体的 chromVAR Z。每一方法或联合分组在左右面板使用完全相同的核、组别和联合深度设计。右列为实际高/低核数。九位沿用原样本身份，两种测量共享供者。[补图 PDF](../figures/S_CRC_same_nucleus.pdf) · [图源](../figures/CRC_ATAC_source.csv)

**补表　类型推定与各级不可估位置。** P006 为唯一可做同类型比较的供者；全系列组成贡献 0/36 个位置可估。联合分组的不可估位置逐一给出登记量、实际原组、共同深度范围、混合箱分母与 HOLD 原因。[P006 同类型原表](../../r3_crc_irinotecan_celltypes_20261123/tables/type_effects.csv) · [本轮逐单位](../tables/unit_effects.csv)"""
    md(MS/"图注.md",cap)
    md(MS/"R3_审阅稿.md","\n\n".join([res,meth,disc,cap,supp]))
    conclusion=f"""# 伊立替康分组与周期 RNA｜六项研究的一页结论

**两法都选中的高分组，35 位可评供者中有 34 位的周期 RNA 比低分组高。** 42 个登记供者位置、83 个培养单位中，47 个单位可做主比较。原两法各自分组为 37/38 位正向。两种单法组在四项研究中有足够分母，只有 UCell 选中时 28/28 位为正，只有 Beyondcell 选中时 22/23 位为正。表中每格为正向/可评供者数及供者等权的平均差，单位为 164 基因平均 log1p(CP10k)。[逐供者主图](figures/R3_irinotecan_donors.pdf) · [图源与实际分母](figures/donor_figure_source.csv)

{total_table}

**幅度要在相同的培养物里比较。** 双方都选中的细胞原分数更极端。结直肠同六位供者在对齐分数和深度后，双方组减仅 UCell 组的平均差从 +0.0468 降到 +0.0261，减仅 Beyondcell 组从 +0.0333 降到 +0.0131。两个脑瘤队列的单法组都还不能判断。[配平前后逐供者](tables/rank_depth_matched_donors.csv) · [逐单位不可估原因](tables/unit_effects.csv)

**结直肠同核测量保留两个例外。** 双方都选中的 9 位供者中，7 位的 RNA 和 E2F 样位点开放均为正。P005 的 RNA 差 −0.0044、开放差 +0.1397，P008 为 +0.0775、−0.0419。原分组在配对邻近正常来源两法均有 9/9 位 RNA 正向。[同核补图](figures/S_CRC_same_nucleus.pdf) · [配对正常结果](../r3_irinotecan_crc_multiome_20261120/tables/B_paired_donor_effects.csv)

**正文写培养物内的表达关联。** P006 邻近正常吸收型上皮只支持一位供者，UCell/Beyondcell 为 +0.0344/+0.0403，放补充。组成贡献 0/36、肿瘤与正常同类型配对各法 0/9 可估。历史筛选仍为 0/24、0/9 达门槛，实测药效沿用原证据等级。[完整 R3 审阅稿](manuscript/R3_审阅稿.md) · [英文资料申请草稿](作者资料申请_英文草稿.md)
"""
    md(ROOT/"一页结论.md",conclusion)
    overview_pdf(one)
    event("manuscript_review","First draft retained; final R2 transition, R3 Results, Methods, Discussion, supplements, legends and local author draft",["scientific-writing"])

def overview_pdf(rows):
    set_style();fig=plt.figure(figsize=(8.27,11.69))
    fig.text(.07,.932,"伊立替康分组与周期 RNA",fontsize=23,fontweight="bold",color=INK)
    fig.text(.07,.886,"六项研究的供者结果与证据边界",fontsize=13,color=GRAY)
    fig.text(.07,.81,"两法都选中时，35 位可评供者中有 34 位的高分组周期 RNA 更高。",fontsize=12.1,fontweight="bold")
    fig.text(.07,.772,"42 个登记供者位置中，原两法各自分组有 37/38 位方向为正。单法组仅在另一法\n严格处于中间时取样。下表每格为正向/可评供者与 164 基因平均差。",fontsize=10.5,va="top",linespacing=1.55)
    ax=fig.add_axes([.065,.475,.87,.235]);ax.axis("off")
    tbl=ax.table(cellText=rows,colLabels=["研究与培养模型","登记","两法都选中","仅 UCell","仅 Beyondcell"],loc="center",cellLoc="left",colLoc="left",colWidths=[.325,.07,.205,.19,.21],bbox=[0,0,1,1])
    tbl.auto_set_font_size(False);tbl.set_fontsize(8.5)
    for (r,c),cell in tbl.get_celld().items():
        cell.set_edgecolor("#dee6e8");cell.set_linewidth(.55)
        if r==0:cell.set_facecolor("#e7f0ee");cell.get_text().set_fontweight("bold")
    blocks=[(.419,"分数配平后的差还剩多少","结直肠同六位供者中，双方组减仅 UCell 组的均值从 +0.0468 降至 +0.0261，\n减仅 Beyondcell 组从 +0.0333 降至 +0.0131。两项脑瘤研究的单法组均不可评。"),
            (.305,"同核测量的两个例外","九位结直肠肿瘤供者中，7 位的同核 RNA 与 E2F 样开放差均为正。P005 的\nRNA/开放为 −0.0044/+0.1397，P008 为 +0.0775/−0.0419。配对邻近正常\n原分组在两法各 9/9 位见正向周期差。"),
            (.167,"哪些结果可进入正文","正文限于相对表达关联。补充保留唯一同类型供者 P006 的正常吸收型上皮\n结果（+0.0344/+0.0403）。组成贡献 0/36、肿瘤与正常同类型配对各法\n0/9 可估。历史筛选达门槛为 0/24 和 0/9。")]
    for y,title,txt in blocks:
        fig.text(.07,y,title,fontsize=12,color="#006954",fontweight="bold");fig.text(.07,y-.024,txt,va="top",fontsize=10.1,linespacing=1.55)
    fig.text(.07,.040,"效应单位为基因平均 log1p(CP10k)；开放差为 chromVAR Z。原图、分母、行键与 SQL 见同目录。",fontsize=8.1,color=GRAY)
    fig.savefig(ROOT/"一页结论.pdf",metadata={"CreationDate":None,"ModDate":None});plt.close(fig)
if __name__=="__main__":main()
