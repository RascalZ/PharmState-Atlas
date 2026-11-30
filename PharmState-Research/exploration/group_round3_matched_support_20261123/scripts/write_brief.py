"""Write the scoped briefing from verified denominators and traceable native comparisons."""

import score_preflight as p


def main():
    check=p.load(p.CHK/"verification.json")
    p.check_files(check["evidence"]+check["native_membership_and_reference_receipts"]+check["code"])
    tab=p.read(p.TAB/"technical_support_by_donor_and_control.csv")
    sets=p.read(p.TAB/"by_control.csv")
    donors=p.read(p.TAB/"by_donor.csv")
    banks=p.read(p.TAB/"by_bank.csv").set_index("bank")
    pairs=check["n_donor_control_rows"]
    passed=check["n_supported_donor_control_rows"]
    n=check["n_unique_registered_nuclei"]
    notes=["# 六套 CRC 匹配对照的评分和分组支持预检","",
        f"**{passed}/{pairs} 个名单与供者组合技术可评。** A、B 各取原始生成编号 C001–C003，"
        f"在同一批 9 位供者的 {n:,} 个肿瘤 PDO 细胞核上检查。A 库通过 {banks.loc['A','n_technically_supported']}/27，"
        f"B 库通过 {banks.loc['B','n_technically_supported']}/27。"
        f"{check['n_lists_with_all_9_donors']}/6 套在全部 9 人中具有共同 RNA 深度支持。"
        "[封存名单](selection_freeze.json) · [两库技术分母](tables/by_bank.csv)","",
        "| 固定名单 | 两法均有有限分数的核 | 分组后同高 / 同低 | 共同深度内同高 / 同低 | 技术可评供者 |",
        "|---|---:|---:|---:|---:|"]
    for r in sets.itertuples():
        notes.append(f"| {r.bank} · {r.source_id} | {r.both_finite:,}/{r.n_registered:,} | "
                     f"{r.joint_high:,} / {r.joint_low:,} | {r.common_depth_high:,} / {r.common_depth_low:,} | "
                     f"{r.n_technically_supported}/{r.n_donors} |")
    min_count=int(min(tab.supported_low.min(),tab.supported_high.min()))
    limited=[]
    for side,col in (("同高","supported_high"),("同低","supported_low")):
        for r in tab[tab[col].eq(min_count)].itertuples():
            limited.append(f"{r.unit_id.split('_')[-1]} 的 {r.set_id.replace('_',' · ')}（{side}）")
    p7=donors.loc[donors.unit_id.eq("GSE294559_P007")].iloc[0]
    notes += ["","每行合计该名单在九位供者中的核数，各行使用的是同一批核。"
        f"逐供者、逐名单的两法有限覆盖率为 {tab.finite_fraction.min():.1%}–{tab.finite_fraction.max():.1%}。"
        f"共同区间内最少的一尾为 {min_count:,} 核，见{'、'.join(limited)}。"
        f"P007 通过 {p7.n_technically_supported}/6 套，六套的同高组为 {p7.common_high_min:,}–{p7.common_high_max:,} 核，"
        f"同低组为 {p7.common_low_min:,}–{p7.common_low_max:,} 核。"
        "[54 行完整结果](tables/technical_support_by_donor_and_control.csv) · [逐供者范围](tables/by_donor.csv) · "
        "[单方法有限、两尾和边界并列](tables/method_group_denominators.csv)",""]
    held=tab.loc[tab.technical_status.eq("HOLD")]
    if len(held):
        notes.append("出现技术 HOLD 的组合为"+"、".join(
            f"{r.unit_id}/{r.set_id}（{r.technical_reason}）" for r in held.itertuples())+"。")
        notes.append("")
    notes += [f"**逐核软件核验覆盖 {check['n_nucleus_control_pairs']:,} 个核与名单组合。** "
        "UCell 2.8.0 从完整原生计数重新计算。Beyondcell 使用冻结的 2.2.2 作者代码，按全 RNA 深度归一化。"
        f"UCell 未舍入臂分数、最终有符号分数及 Beyondcell 分数的最大绝对差依次为 "
        f"{check['max_official_UCell_raw_arm_difference']:.3g}、{check['max_official_UCell_signed_difference']:.3g}、"
        f"{check['max_author_bcs_difference']:.3g}。数值或有限性不一致的组合有 "
        f"{check['n_official_numeric_or_finite_disagreements']:,} 个，单方法标签或联合分组不一致的组合有 "
        f"{check['n_official_label_or_joint_disagreement_cells']:,} 个。"
        "[原软件逐项核对](checks/official_score_comparison.csv) · [共同区间、混合箱及设计的独立核验](checks/verification.json)","",
        "**正式方法仍须决定要用哪种参照。** 原对照匹配平均表达和平均检出率，新对照还匹配各供者相对九人均值的检出模式。"
        "本预检给出了提前锁定的六套名单在真实软件和共同深度门槛下的分组分母。其余 392 套的分组覆盖、"
        "周期结局的完整性与组内变异、真实与对照的效应及排名均未评估。正式采用和科学 release 仍待方法评审。"
        "[冻结门槛](预检方案.md) · [核验口径与复跑](技术口径与复跑.md)"]
    (p.TASK/"主控简报.md").write_text("\n".join(notes)+"\n",encoding="utf-8")
    p.save(p.CHK/"实际技能与验收.json",{"task_id":"dd842fa953cb4029","time_beijing":p.now(),
        "skill":{"name":"statistical-analysis","version":"2.0","role":"primary",
        "source":p.receipt(p.SKILL/"SKILL.md"),"reference":p.receipt(p.SKILL/"references/assumptions_and_diagnostics.md"),
        "use":"Prespecified grouping, depth overlap, design diagnostics and donor-specific denominators."},
        "supervision":{"central_registry_member":False,"local_task_audit":True},
        "acceptance":{"technical_native_check":check["technical_integrity_status"],
        "supported_donor_control_rows":passed,"attempted_donor_control_rows":pairs,
        "scope":"Six prespecified CRC controls only; endpoint-specific eligibility not tested.",
        "selection_hash":p.sha(p.SELECTION),"verification_hash":p.sha(p.CHK/"verification.json")},
        "formal_method_or_release_approval":False})
    print("BRIEF_WRITTEN",passed,"/",pairs,flush=True)


if __name__=="__main__":
    main()
