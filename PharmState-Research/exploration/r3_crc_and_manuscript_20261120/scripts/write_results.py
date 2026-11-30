"""Render Results and the underlying audit counts from the actual tables."""
from context import *

PAPER_DIR = TASK/"manuscript"
SIG_ZH = {"sig-21304":"厄洛替尼","sig-20898":"伊立替康","sig-21426":"奥沙利铂"}
METHOD_ZH = {"ucell_signed":"UCell","bcs":"Beyondcell"}
NAME = {PDAC:"Krieger PDAC PDO",GBM:"GSE173278 GBM PDE",HCMI:"GSE297148 HCMI PDO",
        "GSE185214":"GSE185214 GBM GBO","GSE214295":"GSE214295",CRC:"GSE294559 CRC T-PDO",
        "GSE141946":"GSE141946 GBM GBO","GSE202263":"GSE202263 HGSC PDO","GSE120065":"GSE120065 CRC"}


def count(n):
    return f"{int(n):,}" if pd.notna(n) else "待核"


def nstr(x):
    return "—" if pd.isna(x) else f"{x:+.4f}"


def stage_results(studies,crc):
    block = [
        "## R1 数据资格及分母",
        "本分析按患者来源培养模型、供者和实验条件登记输入。两种测量方式和不同原研究分开汇总。研究内可用的 RNA 输入资格、逐签名是否可分组、周期 M1 是否可估分别报告。原项目的 GSE120065 CRC 子集使用 TPM，共 7 个单位、4 位供者，每单位 88 个细胞，评分和状态比较保持 HOLD。GSE141946 和 GSE202263 仍作为早期小样本背景。"
        " [研究资格及分母](../tables/study_qualification.csv) · [上版 R1](../../cross_study_GSE297148_rights_histology_20261116/revised/Results_审查修订稿.md#r1-患者来源培养模型的数据资格)",
    ]
    mix = studies.set_index("dataset_id").loc["GSE214295","model"]
    clinical = (
        f"Krieger 使用上皮 PDAC PDO。GSE173278 主要层使用第一代、含外源 EGF/FGF 的 Matrigel PDE。"
        f"GSE185214 使用 0 天 CAR-T 未暴露的悬浮 GBM GBO，已知重复供者 UP-8167 已排除，既往治疗未核。"
        f"HCMI 的 GSE297148 为四份胰腺腺癌相关模型的单核 RNA，其中 0110 的病例诊断记录为腺癌 NOS（8140/3）。"
        f"GSE214295 为{mix}，三个 PDO 均纳入，原发肿瘤不入本分析。"
        "可用的培养单位和 RNA 输入规模如下。 [GSE214295 原始配对研究](https://pubmed.ncbi.nlm.nih.gov/38081505/) ·"
        " [组织学勘误](../../database_research_6h_20261120/GSE214295_组织学勘误.md) ·"
        " [HCMI 组织学与数据说明](../../cross_study_GSE297148_rights_histology_20261116/GSE297148许可与0110组织学查证报告.md)"
    )
    block.append(clinical)
    registered = len(crc)
    mapped = int(crc.identity_status.eq("AUTHOR_DONOR_EXPORT_VERIFIED").sum())
    qualified = crc.eligibility.isin(("PASS","PARTIAL"))
    n_ok = int(qualified.sum())
    n_nuclei = crc.loc[qualified,"nuclei_positive_RNA"].sum(min_count=1) if n_ok else np.nan
    if n_ok:
        block.append(
            f"GSE294559 预先登记 {registered} 位肿瘤来源 PDO 供者，{mapped} 位有逐样本作者文库及 H5 归属。"
            f"输入可用的 {n_ok} 位供者共 {count(n_nuclei)} 个有 RNA 计数的核，扩增后均经四天分化。"
            "原研究混合两位患者的核后进行基因型拆分。逐核键按作者 RNA 文库识别，逐供者导出是本轮归属依据。"
            " [原研究](https://doi.org/10.1002/ijc.70103) · [作者 GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294559)"
            " · [逐供者来源与资格](../GSE294559_来源与资格.md)"
        )
    if n_ok<registered:
        why = "、".join(crc.loc[~qualified,"reason"].dropna().drop_duplicates())
        block.append(f"CRC 输入暂停 {registered-n_ok} 位。记录的卡点为 {why}。 [逐供者资格](../tables/crc_input_qualification.csv)")
    table = [
        "| 研究 | 测量 | 登记供者／培养单位 | R3 输入供者／培养单位 | R3 输入细胞或核 | 任一固定对照 M1 可估供者 |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for s in studies.itertuples():
        registered = f"{count(s.n_registered_donors)}／{count(s.n_registered_units)}"
        active = f"{count(s.n_main_donors)}／{count(s.n_main_units)}"
        if s.r3_role=="archived_context":
            bounds,vol,estimated = "早期背景",count(s.n_main_cells_or_nuclei),"—"
        elif s.r3_role=="HOLD":
            bounds,vol,estimated = "HOLD",f"登记 {count(s.n_registered_cells_or_nuclei)}","0"
        else:
            bounds,vol,estimated = active,count(s.n_main_cells_or_nuclei),count(s.r3_donors_with_any_M1)
        table.append(f"| {NAME[s.dataset_id]} | {'单核' if s.measurement=='nucleus' else '单细胞'} | {registered} | "
                     f"{bounds} | {vol} | {estimated} |")
    block += ["\n".join(table), "表中研究规模按供者核查，逐比较的同向、反向及可估数见 R3。GSE120065 行的 616 是登记细胞数。"]
    return block


def membership_results(summary,trace):
    blocks = [
        "## R2 两种评分的相对分组重叠",
        "在每个培养单位、签名和方法内，严格上四分位为预测 S，严格下四分位为预测 R。中间组、阈值并列和无法评分对象均保留。"
        "两法在同一批有限分数对象上沿用原组标签，S 和 R 各自计算交集／并集。先导 12 位中，厄洛替尼两法预测 S 的 Jaccard 供者中位数为 0.699。"
        "只改变紫杉醇签名来源且固定 Beyondcell 时，S 的中位重叠为 0.101。UCell 下，厄洛替尼预测 S 与伊立替康 S、R 的 Jaccard 中位数分别为 0.009、0.497。"
        "这些相关比较均复用同一 RNA。 [上版 R2 证据和来源核对](../../cross_study_GSE297148_rights_histology_20261116/revised/Results_审查修订稿.md#r2-相对预测分组的可追溯性及方法依赖)",
    ]
    s = summary[summary.version.eq(VERSION)&summary.method.eq(METHODS[0])]
    entries = [
        "| 研究 | 厄洛替尼 | 伊立替康 | 奥沙利铂 |",
        "|---|---|---|---|",
    ]
    for ds in STUDIES:
        fields = []
        for sig in SIG_ZH:
            a = s[s.dataset_id.eq(ds)&s.signature_id.eq(sig)].iloc[0]
            v = f"{int(a.n_donors_with_membership)}/{int(a.n_registered_donors)} 位"
            if pd.notna(a.S_Jaccard_donor_median) and pd.notna(a.R_Jaccard_donor_median):
                v += f"，{a.S_Jaccard_donor_median:.3f}／{a.R_Jaccard_donor_median:.3f}"
            fields.append(v)
        entries.append("| "+" | ".join([NAME[ds],*fields])+" |")
    blocks += [
        "图 1D–F 展示每位供者的 S、R 重叠。下表各项为具备两法原分组的供者数／登记供者数，及 S／R Jaccard 供者中位数。GSE173278 先在供者内对单位 Jaccard 等权。",
        "\n".join(entries),
    ]
    a,b = [trace["membership"][k] for k in ("S","R")]
    entity = "核" if trace["dataset_id"]==CRC else "细胞"
    blocks.append(
        f"例如奥沙利铂的 {trace['donor_id']}，两法都有有限分数的分母为 {count(trace['n_both_finite'])} 个{entity}。"
        f"S 交集／并集为 {a['intersection']:,}／{a['union']:,}（{a['jaccard']:.3f}），"
        f"R 为 {b['intersection']:,}／{b['union']:,}（{b['jaccard']:.3f}）。"
        "重叠用原相对分组，M1 的分母以每法深度共同支持为准。 [逐单位交并](../tables/r3_unit_membership.csv)"
        " · [由图追到分母的查询](../queries/06_R3_oxaliplatin_donor_to_unit.csv)"
    )
    blocks.append(
        "先导实测对照以 72 小时增殖抑制 AUC 为终点。跨 12 个 PDO 的逐药 Spearman 相关对六药等权后的均值，UCell 为 0.079，Beyondcell 为 0.065。"
        "供者 bootstrap 95% 区间分别为 [−0.260, 0.383] 和 [−0.284, 0.363]，单侧置换 P 值为 0.254 和 0.291。"
        "既有实测药效预测的预设推进条件未达到。预测 S/R 在下文指相对签名分组。"
        " [先导实测验证](../../../scoring/signature_validation_20261105/验证报告.md)"
    )
    return blocks


def m1_brief(r):
    nick = f"{int(r.n_estimable_donors)}/{int(r.n_registered_donors)}"
    if not r.n_estimable_donors:
        return nick+"，HOLD"
    limits = f"[{nstr(r.effect_min)}, {nstr(r.effect_max)}]"
    return f"{nick}，{int(r.n_same)}/{int(r.n_opposite)}/{int(r.n_zero)}，{nstr(r.effect_mean)} {limits}"


def cycle_results(summary,donors):
    s = summary[summary.version.eq(VERSION)].set_index(["dataset_id","signature_id","method"])
    blocks = [
        "## R3 三条固定签名的周期方向",
        "在每种方法筛选的深度共同支持细胞或核中，使用周期 M1 的预测 S−R 系数。图 1A–C 示 312 基因主版本。"
        "先导方向为厄洛替尼负、伊立替康正、奥沙利铂正。下表各方法依次给出可估／登记位数、同向／反向／恰零位数、研究内供者均值和范围。"
        "幅度单位为平均 log1p(CP10k)。每法使用自己的合格单位，比较两法时另核对共同可估单位的供者数。"
        " [图 1](../figures/Fig1_cycle_and_membership.pdf) · [逐供者总表](../tables/r3_donor_total.csv)",
    ]
    rows = [
        "| 研究 | 固定签名 | UCell | Beyondcell | 两法有同一可估单位的供者 |",
        "|---|---|---|---|---:|",
    ]
    for ds in STUDIES:
        for sig in SIG_ZH:
            a,b = [s.loc[ds,sig,m] for m in METHODS]
            n = int(a.n_donors_same_units_both_methods)
            assert n==b.n_donors_same_units_both_methods
            rows.append(f"| {NAME[ds]} | {SIG_ZH[sig]} | {m1_brief(a)} | {m1_brief(b)} | {n}/{int(a.n_registered_donors)} |")
    blocks.append("\n".join(rows))
    blocks.append(
        "既有研究中，Krieger 三条固定签名两法均为 12/12 位处于先导方向。GSE173278 的厄洛替尼可估供者较少，Beyondcell 仅 5/10 位可估。"
        "HCMI 和胰胆管混合来源 GSE214295 的主版本均在各自可估供者中观察到原方向。GSE185214 的伊立替康两法各 3/4 位可估且均为正，"
        "奥沙利铂分别为 2/4 与 1/4 位可估且为正，厄洛替尼两法均 0/4 位可估。"
        " [研究汇总](../tables/r3_study_summary.csv) · [原研究 GBM HOLD 查询](../queries/01_new_GBM.csv)"
    )
    case = donors[donors.dataset_id.eq(CRC)]
    if case.own_effect.notna().any():
        messages = []
        for sig,title in SIG_ZH.items():
            a = case[case.signature_id.eq(sig)&case.version.eq(VERSION)]
            p = a.pivot(index="donor_id",columns="method",values="same_units_effect").dropna()
            v = int(a.expected_direction.iloc[0])
            same = int(np.sign(p).eq(v).all(axis=1).sum())
            other = int(np.sign(p).eq(-v).all(axis=1).sum())
            different = int((np.sign(p.iloc[:,0])*np.sign(p.iloc[:,1])<0).sum())
            zero = len(p)-same-other-different
            categories = [f"{same}/{len(p)} 位两法均同向"]
            for n,label in ((other,"均反向"),(different,"两法异向"),(zero,"至少一法为零")):
                if n:
                    categories.append(f"{n} 位{label}")
            messages.append(title+" "+"、".join(categories))
        means = s.effect_mean.abs()
        smaller = all((means.loc[CRC]<means.loc[t]).all() for t in (PDAC,GBM))
        scale = "三条比较的 CRC 研究内平均幅度均小于 Krieger 和 GSE173278 的对应值。" if smaller else ""
        blocks.append("GSE294559 的两法共同可估培养单位中，"+"，".join(messages)+"。"+scale
                      +"两法使用各自入组的核与支持深度范围。 [共同单位与两法实际支持分母](../tables/r3_donor_total.csv)")
    else:
        why = "、".join(case.HOLD_reasons.dropna().drop_duplicates()) or "无达到共同深度门槛的单位"
        blocks.append(f"GSE294559 未产生可估的周期 M1。主图使用五项既有研究。暂停原因在逐位置表，记录为 {why[:250]}。")
    nz = case[case.near_zero_flag&case.own_effect.ne(0)]
    flips = case[case.signed_version_flip&case.version.eq(VERSION)]
    if not case.empty:
        p005 = case[case.donor_id.eq(CRC+"::P005")].set_index(["signature_id","version","method"])
        examples = ""
        if not p005.empty:
            ox = p005.loc[("sig-21426",VERSION),"own_effect"]
            ir = p005.loc["sig-20898","own_effect"]
            if ox.notna().all():
                examples += "P005 主版本的奥沙利铂两法分别为 "+ "、".join(nstr(ox.loc[m]) for m in METHODS)+"。"
            if ir.notna().all():
                i1,i2 = ["、".join(nstr(ir.loc[v,m]) for m in METHODS) for v in (VERSION,REDUCED)]
                examples += f"去掉签名输入后，P005 的伊立替康由 {i1} 变为 {i2}。"
        blocks.append(f"CRC 的 312 和 164 基因版合计 {case.own_effect.notna().sum()}/{len(case)} 个供者×签名×方法×版本位置可估。"
                      f"其中 {len(nz)} 个为非零且绝对差小于 0.01。{len(flips)} 个供者×签名×方法比较换版本后翻向。"+examples+
                      "在既有 HCMI 研究的 0073，奥沙利铂 UCell 由 +0.00230 变为 −0.00337。"
                      "Krieger 与 GSE173278 的历史缩减版周期归档采用原敏感性设计，该两研究的缩减版周期 M1 无归档估计。"
                      " [近零和翻向位置](../tables/r3_near_zero_and_version_flip.csv) · [两个版本与不可估记录](../tables/r3_donor_total.csv)")
    blocks.append(
        "周期程序与评分输入有直接重叠。既有完整 M1 对照与去掉 11 条签名输入的缩减版本一起用于界定方向的适用范围。"
        "首轮 24 项药物×程序候选中 0/24 通过全部预定跨研究门槛，后续 9 个非周期候选中 0/9 通过。"
        "本轮的描述性方向对照沿用原筛选记录。5-FU 的同细胞深度步骤单列。"
        " [原筛选和 5-FU 补充](补充结果.md)"
    )
    return blocks


def colow_results():
    p = BASE/"tables/colow_studies.csv"
    d = read(p)
    results = d[d.version.eq("fixed_full")].set_index(["dataset_id","method"])
    rows = [
        "| 研究与测量 | 方法 | 可用／登记 | S 实际比例 | R 实际比例 | S−R（百分点） | S 更高／可用 |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for ds,label in ((PDAC,"Krieger PDO 细胞"),(HCMI,"HCMI PDO 核")):
        for m in METHODS:
            x = results.loc[ds,m]
            n = int(x.estimable_donors)
            rows.append(f"| {label} | {METHOD_ZH[m]} | {n}/{int(x.registered_donors)} | {x.mean_S_pct:.1f}% | "
                        f"{x.mean_R_pct:.1f}% | {x.mean_difference_pp:+.2f} | {int(x.positive)}/{n} |")
    return [
        "## R4 奥沙利铂相对分组中的三程序共低",
        "先前逐程序 M2 检查中，Krieger 与 HCMI 的奥沙利铂预测 S 组在共同支持范围内分别呈较低的 EMT、缺氧和凋亡相关表达。"
        "在该观察之后，按原相同支持集检查同一个细胞或核的三个评分是否同时低于各自 Q25。完整三程序包含 194、190、159 个基因。"
        "图 2 使用实际共低比例。在各单位先计算组内事件数除以支持数，随后对可用供者等权。 [图 2](../figures/Fig2_oxaliplatin_159_actual.pdf)"
        " · [组别分子分母](../tables/figure2_actual_rates_source.csv)",
        "\n".join(rows),
        "先导 p100 的实际 S−R 差在 UCell 为 −0.67 个百分点，Beyondcell 为 +3.21 个百分点。"
        "p003 的 UCell 支持仅 S=60、R=91，未计入研究等权比例。合格支持中的实际零事件保留。"
        "条件模型受原支持及零事件规则约束，详细分母和标准化关联另见补充。两个外部来源缺 GPX1，完整 159 基因终点各法为 0/3 和 0/4。"
        "补充表列出删除 GPX1 的 158 版和 HCMI 图 2 事件贡献。 [图 2 来源](../tables/figure2_actual_rates_source.csv) · [补充结果](补充结果.md)",
    ]


def main():
    frozen()
    studies,crc,summary,donors = [read(TABLE/f"{n}.csv") for n in
        ("study_qualification","crc_input_qualification","r3_study_summary","r3_donor_total")]
    trace = load(CHECK/"reader_query_to_denominators.json")
    sections = ["# Results"]
    sections += stage_results(studies,crc)
    sections += membership_results(summary,trace)
    sections += cycle_results(summary,donors)
    sections += colow_results()
    PAPER_DIR.mkdir(exist_ok=True)
    (PAPER_DIR/"Results.md").write_text("\n\n".join(sections)+"\n",encoding="utf-8")
    print("RESULTS_RENDERED",len(donors),len(summary))


if __name__=="__main__":
    main()
