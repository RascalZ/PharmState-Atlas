"""Audit original hashes, cross tables, donor and study estimates, native IDs, SQLite queries and report links."""
from agreement import *
from database import RO,query
from contextlib import closing
import argparse
import re
import subprocess
import sqlite3
import platform
def seals():
    for name in ("first_review_freeze","protocol_freeze","membership_freeze","support_freeze"):
        j=load(CHK/(name+".json"));require(j["artifacts"])
        for v in ("source_tables","core_and_cases"):
            if v in j:require(j[v])
    print("VERIFIED_PRE_EFFECT_INPUTS_AND_SUPPORT")
def approx(a,b):np.testing.assert_allclose(a,b,rtol=0,atol=1e-12,equal_nan=True)
def docs():
    files=[ROOT/"README.md",ROOT/"一页结论.md",ROOT/"技术核验与复跑.md",*sorted(MS.rglob("*.md"))]
    links=[]
    for path in files:
        body=path.read_text(encoding="utf-8")
        for v in re.findall(r"\[[^\]]+\]\(([^)]+)\)",body):
            if v.startswith(("https://","http://","#")):continue
            target=path.parent/v.strip("<>")
            assert target.exists(),(path,v)
            links.append({"document":rel(path),"target":rel(target)})
    write(CHK/"verified_links.csv",links)
    return len(links)
def tech(ind,ax,raw,dbinfo,membership,rankq,nd):
    sample=ind[ind.unit_id.eq("GSE294559_P001")&ind.comparison.eq("both")].iloc[0]
    source=load(CHK/"author_materials.json")
    r=ROOT/"技术核验与复跑.md"
    txt=f"""# 技术核验与复跑

2026-11-23。项目内统计与作图运行时、签名、83 单位名单、原输入和资格门槛已在新系数估计前固定。第一版 R3、交叉表和支持名单分别留有带时间的 SHA256 检查点。现行项目 release 为 HOLD_FOR_SCIENTIFIC_VALIDATION。本轮交付内部描述性比较。[输入清单](inputs/source_hashes.csv) · [分析方案](protocol.json) · [按阶段记录](checks/activity.jsonl)

## 从项目根运行

在 Windows PowerShell 进入项目根目录后，以下命令可复用已封存的原输入、分组及支持名单，重拟合所有新模型、回算、重画图、生成稿件并更新本轮数据库副本。每次只写当前任务目录。表格为 UTF-8 CSV，空的计数/估计在 SQLite 中为 NULL。

"""
    ps="$r3 = Join-Path (Get-Location) 'PharmState-Research/exploration/r3_irinotecan_method_agreement_20261123/run.ps1'"
    txt+="\x60\x60\x60powershell\n"+ps+"\n& $r3 -Stage Replay\n& $r3 -Stage Verify\n\x60\x60\x60\n\n"
    txt+="""Prepare 在首次运行时依次生成原证据稿、冻结方案、核对 P001/JK152、铺开 83 单位交叉表、建立所有深度及分数匹配名单；已有检查点则核验散列。Fit 重算主模型、同核模型和同分位/同深度对照。Report 生成汇总、稿件、图与本地库。Replay 把以上步骤串联并核验。独立环境使用项目现有 Python、R 和绘图库。[软件版本](protocol.json) · [复跑入口](run.ps1)

## 逐细胞和独立回算

"""
    txt+=f"""登记 83 个培养单位、42 个研究内供者、192,053 个细胞/核。57 个可观测单位的标签交叉表加回 185,489 个成员；26 个单位仅有登记分母。逐细胞验证原标签，按每单位两法均有限的子集核对原交并集及 Jaccard。阈值并列、不可分类、未评分均保留。原两法 {len(raw)} 个可估 M1 均使用归档实际 ID 重放，系数和归档权重回推的最大绝对误差为 {raw.max_abs_error.max():.3g}。两个不同方法间的核 ID 可重合。[先导轴检查](checks/pilot_P001_JK152.csv) · [原系数核对](checks/original_coefficient_replay.csv)

独立实现从旧输入重建 P001 和 JK152 四个外植体的三个分组，逐个核对原成员、共同深度后的 ID 和两端分母。15 个比较的位置名单均一致，其中 {ind.table_beta.notna().sum()} 个有可复算的 M1 系数。最大误差 {ind.abs_error.max():.3g}。P001 双方组原为 {sample.raw_S:.0f}/{sample.raw_R:.0f} 个核，深度后 {sample.depth_S:.0f}/{sample.depth_R:.0f}；独立公式估计 {sample.independent_beta:+.9f}。对九份结直肠 PDO 从原 RNA、盲质控和固定模体表再次独立重建联合深度区间，同一名单的 RNA 与 ATAC 最大系数误差分别为 {ax.RNA_abs_error.max():.3g} 和 {ax.ATAC_abs_error.max():.3g}。[RNA 名单与系数](checks/independent_P001_JK152.csv) · [九供者联合模型复核](checks/independent_nine_M2.csv)

图源中 210 个供者×分组位置均可通过只读查询追至培养单位和实际入模 ID。逐研究、逐比较从图源重算可评人数、方向、两端数目和均值，并与研究汇总比对。共同可评单位在每个对照中逐人核对。分位/深度匹配通过的两两高端和低端在各 5×5 箱有相同数量；保留位置中两项协变量的最大绝对标准化均值差为 {rankq:.4f}。[匹配清单](support/matched_rank_depth_cells.csv.gz) · [图源复算](checks/summary_from_figure.csv)

## 两种只读查询

默认供者示例 JK152 的双方组来自四个单位。GSM5264740 的双方组为 201/198，另两项只有 UCell 56/74、只有 Beyondcell 52/73 个深度可比细胞。GSM5264674 为无合格逐细胞输入的例子。以下命令在同一 PowerShell 会话运行。[SQL 1](queries/01_figure_point.sql) · [SQL 2](queries/02_unit_limits.sql) · [JK152 查询结果](queries/01_JK152_both.csv) · [受限单位结果](queries/02_GSM5264740_restricted.csv)
"""
    txt+="\n\x60\x60\x60powershell\n& $r3 -Stage Query -Query point -Id 'GSE173278/GSE173278::JK152/both'\n& $r3 -Stage Query -Query unit -Id 'GSE173278__GSM5264740'\n& $r3 -Stage Query -Query unit -Id 'GSE173278__GSM5264674'\n& $r3 -Stage Query -Query inherited -Id 'P006_normal_ucell_signed'\n\x60\x60\x60\n\n"
    txt+=f"""任务 SQLite 来自上轮只读库备份，继承 {dbinfo['inherited_tables']} 张表，增加 {len(dbinfo['new_rows_by_table'])} 张表。原库散列、继承表行数及 P006 原查询结果均核对；任务库通过 integrity_check。[库核验与表行数](checks/database_receipt.json)

## 作者类型资料

先前核对过 {source['public_sources']} 条正式检索记录、18 份作者原生轴。本轮再扫描共享项目的研究名、文库名、作者对象名称和新增表头，未找到新增的可按 GEX 文库和原条码连接的作者上皮类型表。组成贡献仍为 0/36 个位置可估。可由作者提供最终逐核标签或带核到簇成员及最终簇注释的对象，并说明未分类/质控状态。英文邮件保存在本地供审阅。[本地复核记录](checks/author_materials.json) · [前次来源明细](../r3_crc_irinotecan_celltypes_20261123/tables/source_inventory.csv) · [邮件草稿](作者资料申请_英文草稿.md)
"""
    md(r,txt)
def main():
    seals()
    top=read(FIG/"donor_figure_source.csv");u=read(TAB/"all_unit_effects.csv");st=read(TAB/"study_summary.csv")
    g=read(TAB/"unit_effects.csv");m=read(TAB/"unit_membership.csv");c=read(TAB/"label_cross.csv")
    assert len(top)==210 and top.point_id.is_unique and len(u)==415 and len(g)==249 and len(c)==2988
    assert len(m)==83 and m.n_registered.sum()==192053 and m.input_present.sum()==57 and m.both_groupable.sum()==55
    assert m.both_finite.sum()==154289 and m.uS_bR.sum()==210 and m.uR_bS.sum()==221
    for v in m.itertuples():
        z=c[c.unit_id.eq(v.unit_id)];assert len(z)==36
        if v.input_present:assert z.n.notna().all() and z.n.sum()==v.n_registered
        else:assert z.n.isna().all()
    j=top[top.comparison.isin(COMPS)].groupby("comparison").effect164
    assert j.count().to_dict()=={"both":35,"ucell_only":28,"bcs_only":23}
    assert j.apply(lambda x:x.gt(0).sum()).to_dict()=={"both":34,"ucell_only":28,"bcs_only":22}
    assert not (g.effect164.notna()^g.effect312.notna()).any()
    summary=[]
    with closing(RO(DB)) as con:
        assert con.execute("PRAGMA integrity_check").fetchone()==("ok",)
        assert con.execute("SELECT count(*) FROM ma_cell_labels").fetchone()[0]==185489
        for x in top.itertuples():
            rows=query(con,"point",x.point_id);assert len(rows)==x.n_registered_units
            assert rows.unit_fit_high.eq(rows.actual_high_ids).all() and rows.unit_fit_low.eq(rows.actual_low_ids).all()
            assert rows.unit_fit_high.sum()==x.S and rows.unit_fit_low.sum()==x.R
            approx(rows.unit_M1_164.mean(),x.effect164)
    for (s,k),z in top.groupby(["dataset_id","comparison"]):
        v=st[st.dataset_id.eq(s)&st.comparison.eq(k)&st.scope.eq("own")&st.outcome.eq("effect164")].iloc[0]
        e=z[z.effect164.notna()]
        assert v.n_donors==len(e) and v.registered_donors==len(z) and v.positive==e.effect164.gt(0).sum() and v.S==e.S.sum() and v.R==e.R.sum()
        approx(v["mean"],e.effect164.mean())
        assert np.isfinite(v.ci_low)==(len(e)>=6) and np.isfinite(v.loo_min)==(len(e)>=3)
        summary.append(dict(dataset_id=s,comparison=k,registered=len(z),estimated=len(e),positive=int(e.effect164.gt(0).sum()),S=e.S.sum(),R=e.R.sum(),mean=e.effect164.mean(),reproduced=True))
    write(CHK/"summary_from_figure.csv",summary)
    common=read(TAB/"common_unit_donors.csv")
    for (name,s,d),z in common[~common.scope.eq("own")].groupby(["scope",*DKEY]):
        exp=u[u.dataset_id.eq(s)&u.donor_id.eq(d)&u.comparison.isin(z.comparison.unique())]
        valid=set.intersection(*[set(g[g.effect164.notna()].unit_id) for _,g in exp.groupby("comparison")])
        for v in z.itertuples():
            assert valid==(set(v.fit_units.split("|")) if pd.notna(v.fit_units) else set())
            q=exp[exp.unit_id.isin(valid)&exp.comparison.eq(v.comparison)]
            approx(q.effect164.mean(),v.effect164)
    bal=read(TAB/"rank_depth_balance.csv");ok=bal[bal.balance_status.eq("balance_pass")]
    rankq=ok[["after_rank_SMD","after_D_SMD"]].abs().max().max();assert rankq<=.1
    matched=read(SUP/"matched_rank_depth_cells.csv.gz")
    for (unit,pair,arm,rb,bb),z in matched.groupby(["unit_id","pair","arm","rank_bin","depth_bin"]):
        v=z.groupby("comparison").size();assert len(v)==2 and v.nunique()==1
    af=read(FIG/"CRC_ATAC_source.csv");z=af[af.comparison.eq("both")]
    assert len(z)==9 and z.S.sum()==5446 and z.R.sum()==5470 and (z.same_RNA_M2.gt(0)&z.same_ATAC_Z_M2.gt(0)).sum()==7
    assert z.same_RNA_M2.gt(0).sum()==z.same_ATAC_Z_M2.gt(0).sum()==8
    ax=read(CHK/"independent_nine_M2.csv");ind=read(CHK/"independent_P001_JK152.csv");raw=read(CHK/"original_coefficient_replay.csv")
    assert len(ax)==9 and max(ax.RNA_abs_error.max(),ax.ATAC_abs_error.max())<1e-12 and ax.same_native_ids.all()
    assert len(ind)==15 and ind.same_IDs.all() and ind.abs_error.max()<1e-12 and len(raw)==100 and raw.max_abs_error.max()<1e-12
    gate=load(CHK/"author_materials.json");assert not gate["additional_name_candidates"] and not gate["additional_header_key_candidates"]
    dbinfo=load(CHK/"database_receipt.json");require([dbinfo["database"],dbinfo["parent"]])
    tech(ind,ax,raw,dbinfo,m,rankq,len(top));nlink=docs()
    pdfs=[ROOT/"一页结论.pdf",FIG/"R3_irinotecan_donors.pdf",FIG/"S_CRC_same_nucleus.pdf"]
    for path in pdfs:
        inp=subprocess.run(["pdfinfo",str(path)],capture_output=True,check=True).stdout
        assert re.search(rb"Pages:\s+1\b",inp)
    exported=subprocess.check_output(["pdftotext","-layout","-enc","UTF-8",str(pdfs[0]),"-"]).decode("utf-8")
    assert chr(92)+"n" not in exported and all(token in exported for token in ["34 位","0/36","+0.0261","−0.0419"])
    # Filesystem inputs can be traced even when the archive is opened without a running database.
    receipt_paths=[*sorted(TAB.glob("*.csv")),*sorted(MS.rglob("*.md")),*sorted(FIG.iterdir()),
          *sorted((ROOT/"queries").glob("*")),*sorted((ROOT/"scripts").glob("*.*")),
          ROOT/"run.ps1",ROOT/"README.md",ROOT/"一页结论.md",ROOT/"一页结论.pdf",ROOT/"技术核验与复跑.md",ROOT/"作者资料申请_英文草稿.md",
          DB,CHK/"independent_P001_JK152.csv",CHK/"independent_nine_M2.csv",CHK/"summary_from_figure.csv",CHK/"database_receipt.json"]
    save(CHK/"delivery_verification.json",{"checked_at":now(),"status":"PASS","figure_positions":len(top),"all_points_retraced":len(top),
         "study_summaries_rederived":len(summary),"local_markdown_links_checked":nlink,"pdf_pages":{p.name:1 for p in pdfs},
         "separate_m1":len(ind),"separate_m2":len(ax),"max_original_M1_error":raw.max_abs_error.max(),
         "max_joint_M1_error":ind.abs_error.max(),"max_joint_M2_error":max(ax.RNA_abs_error.max(),ax.ATAC_abs_error.max()),
         "source_database_unchanged":True,"release_scientific_gate":load(REPAIR/"current_repair_release.json")["scientific_method_gate"],
         "artifacts":[receipt(p) for p in receipt_paths]})
    event("delivery_verified","All 210 figure points traced to actual model denominators, 30 study summaries reconciled, source DB unchanged",["statistical-analysis","scientific-writing","scientific-visualization"])
    print("DELIVERY_VERIFIED",len(top),"figure points;",len(summary),"study estimates;",nlink,"local links")
if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("stage",choices=["seals","delivery"]);v=parser.parse_args()
    if v.stage=="seals":seals()
    else:main()
