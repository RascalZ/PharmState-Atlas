"""Generate the review note and versioned field catalogue from local, checked artifacts."""

from common import AUD, TAB, TASK, VERSION, approved_scope, getj, putcsv, readcsv


def dictionary():
    cols = []

    def add(entity, fields, grain, key, source, version, meaning, availability):
        for field in fields.split("|"):
            cols.append(
                {
                    "entity": entity,
                    "field": field,
                    "one_row_per": grain,
                    "join_key": key,
                    "source": source,
                    "source_or_method_version": version,
                    "interpretation": meaning,
                    "local_status": availability,
                }
            )

    geo = "tables/array_disposition_37.csv"
    chem = "tables/s2b_keys_60.csv"
    au = "tables/published_auc_60.csv"
    a19 = "tables/line_auc_medians_19.csv"
    scores = "tables/blind_line_scores_19.csv"
    add(
        "sample",
        "gsm|native_title|geo_individual|geo_source|geo_tissue",
        "GEO sample",
        "study + gsm",
        geo,
        "GSE64392/GPL16686",
        "Author sample accession, title, patient tag, tissue and material",
        "source verified",
    )
    add(
        "sample",
        "donor|pdo|status|n_parent_records",
        "GEO sample",
        "study + gsm",
        geo,
        "GEO title/traits to S2b v1",
        "Study-specific names; normal arrays have no tumor-line key; preserve source exclusions",
        "verified study-local mapping",
    )
    add(
        "drug",
        "drug_id|screen_label|reagent_label|s2a_row",
        "S2a entry",
        "study + drug_id",
        chem,
        "Cell 2015 S2a row 46",
        "1088, parent irinotecan; salt label as printed, parent CID 60838; SN-38 is distinct",
        "source verified",
    )
    add(
        "assay",
        "source_sheet|source_row|gsm|pdo|donor|days|readout|max_uM|lower_nominal_uM",
        "S2b record",
        "study + source_sheet + source_row",
        chem,
        "Cell 2015 S2b and S3",
        "6 days; CellTiter-Glo; 5 uM top dose; nominal 5/256 uM based on four fourfold dilutions",
        "source / derived lower bound distinguished",
    )
    add(
        "assay",
        "published_AUC",
        "S2b record",
        "study + s2b_row",
        au,
        "Cell 2015 S2b 1088",
        "Published normalized relative-viability area; larger means greater residual viability",
        "source verified",
    )
    add(
        "line_assay",
        "auc_median|auc_min|auc_max|n_repeats|s2b_rows|direction|assay_version",
        "assayed PDO line",
        "study + pdo + drug_id + assay_version",
        a19,
        "van_de_Wetering_2015_S2b_1088_6d",
        "Within-line published record aggregation; maintain the original 60 row keys",
        "derived univariate measurement",
    )
    add(
        "link_evidence",
        "same_line|same_passage|same_aliquot|rna_assay_order",
        "paired line",
        "study + pdo + gsm",
        scores,
        "GSE64392 and Cell 2015 S2",
        "Line identity verified; same passage, aliquot and RNA vs screening time unknown",
        "verified / unknown as recorded",
    )
    add(
        "annotation",
        "panel|gene|n_unique_clusters|cluster_ids|in_indicator",
        "requested panel gene",
        "measurement_version + panel + gene",
        "tables/panel_coverage_664.csv",
        VERSION,
        "Maintain missing and ambiguous genes; prior 164/250/250 targets",
        "versioned measurement provenance",
    )
    add(
        "annotation",
        "probe|entrez|symbol",
        "included array cluster",
        "platform + annotation_version + probe",
        "tables/rank_background_map.csv.gz",
        "HuGene 8.8.0; OrgDb 3.19.1",
        "28,634 unambiguous clusters defining 25,971 background genes",
        "frozen rank background",
    )
    add(
        "chip_indicator",
        "n_background|n_cycle|n_sig_up|n_sig_down|cycle_rank|up_rank|down_rank|signature_rank|score_version",
        "GSM/line",
        "study + gsm + score_version",
        scores,
        VERSION,
        "Average within-array fractional ranks, including ties; up minus down for sig-20898; chip-local measure",
        "outcome-blind derived measurement",
    )
    add(
        "method_provenance",
        "protocol_sha256|independent_R_score_max_abs_diff|scope_real_model_evaluated_donors",
        "audit version",
        "study + protocol hash",
        "audit/acceptance.json",
        VERSION,
        "Inputs, method, independent checks and current scoped-use status",
        "technical provenance",
    )
    actual = approved_scope()
    status = (
        "exploratory scoped result"
        if actual
        else "reserved pending scoped approval; no numerical estimate"
    )
    add(
        "heldout_line",
        "prediction_cycle|prediction_cycle_signature|ae_cycle|ae_cycle_signature|delta",
        "held-out line",
        "protocol hash + pdo",
        "tables/real_line_predictions_19.csv" if actual else "protocol.json",
        VERSION,
        "Both models leave out the entire donor; delta = absolute error of C minus absolute error of C+S",
        status,
    )
    add(
        "heldout_donor",
        "mae_cycle|mae_cycle_signature|delta",
        "held-out donor",
        "protocol hash + donor",
        "tables/donor_review_18.csv",
        VERSION,
        "Average of line-level absolute errors within that donor using equal line weights",
        status,
    )
    add(
        "donor_influence",
        "delta_after_revalidation|change_from_full|strict_sign_flip",
        "deleted donor",
        "protocol hash + deleted_donor",
        "tables/real_donor_deletions_18.csv" if actual else "protocol.json",
        VERSION,
        "Delete person and all its lines, rerun whole validation",
        status,
    )
    putcsv(TAB / "database_fields.csv", cols)


def run():
    blind = getj(AUD / "blind_scoring.json")
    end = getj(AUD / "endpoint_measurement.json")
    v = getj(AUD / "acceptance.json")
    actual = approved_scope()
    if actual:
        z = getj(AUD / "real_validation.json")
        ds = readcsv(TAB / "real_donor_errors_18.csv")
        dr = readcsv(TAB / "real_donor_deletions_18.csv")
        worst = min(ds, key=lambda r: float(r["delta"]))
        best = max(ds, key=lambda r: float(r["delta"]))
        low = min(dr, key=lambda r: float(r["delta_after_revalidation"]))
        high = max(dr, key=lambda r: float(r["delta_after_revalidation"]))
        rcheck = v["independent_R_model"]
        eligible = f"""**在这 18 位供者中，加入伊立替康签名后，预测新供者的平均绝对误差从 {z["mae_cycle"]:.5f} 升至 {z["mae_cycle_signature"]:.5f}。** 以仅周期模型的误差减去周期加签名模型的误差，差值为 **{z["delta"]:+.5f} 个 AUC 单位**。评分、终点和验证方案均在拟合前冻结，局部批准见本次决定记录。[冻结方案](protocol.json) · [本次批准](audit/scientific_scope.json)

加入签名后，{z["n_improved"]}/18 位供者误差减小，{z["n_worse"]}/18 位增大。改善最多的是 {best["donor"]}（少 {float(best["delta"]):.5f}），误差增加最多的是 {worst["donor"]}（多 {-float(worst["delta"]):.5f}）。逐一删去整位供者并从头验证后，总体差为 **{z["delete_min"]:+.5f}**（删 {low["deleted_donor"]}）至 **{z["delete_max"]:+.5f}**（删 {high["deleted_donor"]}），{z["delete_flip_count"]}/18 次翻向。该范围描述单人影响。本试点未见平均预测增益，适合作为补充材料中的实测阴性结果。[补充图](figures/逐供者留出误差.pdf) · [逐供者结果及图源](tables/donor_review_18.csv) · [逐株预测](tables/real_line_predictions_19.csv) · [删人复算](tables/real_donor_deletions_18.csv)

R 从原始 S2b 读回 60 条药敏记录，用 GEO 样本信息和独立 R 芯片分数重新连接、取中位数、拟合。两套实现的 38 个主验证预测最大绝对差为 {float(rcheck["max_prediction_difference"]):.2g}，两个总体 MAE 及其差值最大绝对差为 {float(rcheck["max_overall_difference"]):.2g}，18 个删人差值最大绝对差为 {float(rcheck["max_delete_delta_difference"]):.2g}。[独立 R 核验](audit/R_model_readback.csv)"""
    else:
        eligible = """**19 株的两个芯片指标及 60 条母药 AUC 已核对。签名能否减少留出误差，目前没有实测估计。** 本轮书面委托指明了试点及做法，保留了局部科学放行条件。当前 release 为算法与数据链诊断，核过的项目记录仍将芯片药效拟合列为待批准。18 位供者的表达、同株药敏分母及训练设计均满足预案。实测模型已运行 0/18 个主验证折，两项 MAE、误差差及删人范围均留空。

补充材料可使用来源、分母、芯片指标和测量复核图。药效增益的唯一待决条件是项目负责人明确同意将这套整株指标与作者 6 天 AUC 用于本队列的探索性留出验证。原孔、同传代和同分装信息的缺失已列为研究局限。[逐株测量图](figures/芯片测量与分母.pdf) · [芯片逐株数值及图源](tables/blind_line_scores_19.csv) · [逐供者状态](tables/donor_review_18.csv) · [局部用途记录](audit/scientific_scope.json)"""
    C, S = blind["cycle_range"], blind["signature_range"]
    report = f"""# 乌得勒支 18 位供者的整株芯片与伊立替康单药活力

{eligible}

**身份与实测终点。** GSE64392 有 37 张芯片。15 张来自正常类器官，22 张来自肿瘤，其中 P5、P24b、P27 缺本药单药记录。其余 19 株对应 18 人、60 条 S2b 记录，每株 2–6 条。P19a（GSM1570190）和 P19b（GSM1570191）各有 3 条，S2b 第 1824–1826、2082–2084 行，统计归为一位供者。作者药号 1088 的 S2a 试剂名为 Irinotecan trihydrochloride，S2b 名为 Irinotecan。使用 6 天 CellTiter-Glo 相对活力 AUC，数值越大，剩余活力越高。逐株中位数为 {end["line_median_range"][0]:.5f}–{end["line_median_range"][1]:.6f}。共同名义剂量范围为 5/256–5 µM。原板孔及积分横轴实现未公开。[60 条原表行号](tables/published_auc_60.csv) · [逐株重复与中位数](tables/line_auc_medians_19.csv) · [作者 S2](https://ars.els-cdn.com/content/image/1-s2.0-S0092867415003736-mmc3.xlsx)

**结局盲态的芯片复核。** Affymetrix GPL16686 的作者 RMA-sketch 矩阵含 53,617 个探针簇。固定注释保留 28,634 个簇，得到 25,971 个基因。19/19 株都测到原 164 个周期基因中的 158 个，sig-20898 上调及下调两臂分别有 238/250、228/250 个。以同一芯片的分数秩计算，周期指标范围为 {C[0]:.4f}–{C[1]:.4f}，有向签名范围为 {S[0]:+.4f} 至 {S[1]:+.4f}。两指标的供者等权相关为 {blind["donor_weighted_predictor_correlation"]:.3f}。324 个主验证及删人训练设计均满秩。独立 R 复算全部 19 株，两实现最大绝对差 {v["independent_R_score_max_abs_diff"]:.2g}。[测量与分母图](figures/芯片测量与分母.pdf) · [逐基因覆盖](tables/panel_coverage_664.csv) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE64392)

**18 人的解释边界。** 芯片取自标准 HISC 培养两天后的基础培养物。有同株证据，RNA 与药板的同传代、同分装及确切先后未知。两模型的训练折单独标准化，作者在样本发布前已做的平台归一化仍是共同前提。设计模拟另列。在无额外签名信息的假设下，18 人的 5,000 次模拟仍有 1,003 次出现正差，其中 704 次删去一人后失去正向。模拟的误差单位为假定残差标准差，实测误差的单位是作者 AUC。研究可解释的范围限于本项体外株级读数。[模拟简报](../group_round4_utrecht_design_20261123/模拟简报.md) · [逐字段入库建议](tables/database_fields.csv) · [方法与复跑](README.md)
"""
    (TASK / "中文简报.md").write_text(report, encoding="utf-8")
    dictionary()


if __name__ == "__main__":
    run()
