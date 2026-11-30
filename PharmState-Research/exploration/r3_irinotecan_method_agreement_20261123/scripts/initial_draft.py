"""Write and pin the existing-evidence R3 before opening new outcome contrasts."""
from contextlib import closing
import sqlite3
from agreement import *

def main():
    folders()
    ck=CHK/"first_review_freeze.json"
    if ck.exists():
        require(load(ck)["artifacts"])
        print("EXISTING_REVIEW_DRAFT_VERIFIED")
        return
    assert not (TAB/"unit_effects.csv").exists()
    release=load(REPAIR/"current_repair_release.json")
    errata=load(REPAIR/release["active_eligibility_errata"])
    assert release["scientific_method_gate"]=="HOLD_FOR_SCIENTIFIC_VALIDATION" and "GSE131640" in errata["overrides"]
    d=selected(DONOR)
    u=selected(UNIT)
    a=selected(TBL_A); b=selected(TBL_B); b=b[b.version.eq(VERSION)]
    t=read(TYPES/"tables/donor_positions.csv")
    q=read(ROSTER)
    model=read(CRC/"tables/study_qualification.csv").set_index("dataset_id")
    assert len(q)==83 and q.input_file.isna().sum()==26 and len(u)==166 and len(d)==84
    ledger=[]
    def entry(key,source,rows,study,donors,cultures,method,version,units,stat,value,num=None,den=None,S=None,R=None):
        ledger.append({"claim_id":key,"study":study,"donors":donors,"culture_or_model":cultures,
            "method":method,"genes_or_motif":version,"effect_unit":units,"statistic":stat,"value":value,
            "numerator":num,"denominator":den,"source_S":S,"source_R":R,"source_table":loc(source),"source_row_key":rows})
    def cells(x,method):
        field="effect_164_paired"
        e=x[x[field].notna()]
        return len(e),int((e[field]>0).sum()),e[field].mean(),int(e.paired_S.sum()),int(e.paired_R.sum())
    lines=[]
    for study in STUDIES:
        z=d[d.dataset_id.eq(study)]
        vals=[]
        for k,m in enumerate(METHODS):
            h=z[z.method.eq(m)]; n,pos,mean,S,R=cells(h,m)
            ids=h.loc[h.effect_164_paired.notna(),"donor_id"].tolist()
            key=f"{study}/{m}/sig-20898/effect_164_paired finite"
            base=(DONOR,key,study,"|".join(ids),model.loc[study,"model"],m,164)
            entry(f"old_{study}_{m}_direction",*base,"donors","positive / eligible",pos,pos,n,S,R)
            entry(f"old_{study}_{m}_mean",*base,"mean log1p(CP10k)","equal donor mean",mean,None,n,S,R)
            vals.append(f"{pos}/{n}，{signed(mean)}")
        lines.append(f"| {DISP[study]} | {'单核' if model.loc[study,'measurement']=='nucleus' else '全细胞'} | {len(h)} | "+" | ".join(vals)+" |")
    e=d[d.effect_164_paired.notna()]
    ids=[set(e[e.method.eq(m)].donor_id) for m in METHODS]
    assert ids[0]==ids[1] and len(ids[0])==38 and all(e[e.method.eq(m)].effect_164_paired.gt(0).sum()==37 for m in METHODS)
    for m in METHODS:
        h=e[e.method.eq(m)]
        entry("old_all_"+m,DONOR,f"sig-20898/{m}/finite effect_164_paired","six","|".join(sorted(ids[0])),"42 registered donor-study positions",m,164,"donors","positive / evaluable",37,37,38,h.paired_S.sum(),h.paired_R.sum())
    for m in METHODS:
        aa=a[a.method.eq(m)];bb=b[b.method.eq(m)]
        assert len(aa)==len(bb)==9 and aa.same_ATAC_Z_M2.gt(0).sum()==8 and bb.delta_normal.gt(0).all() and bb.both_tissues_positive.sum()==8
        for f0,z,metrics,ver,ss,rs in [(TBL_A,aa,("same_RNA_M2","same_ATAC_Z_M2"),"164 + MA0024.3","n_joint_S","n_joint_R"),
                           (TBL_B,bb,("delta_normal","delta_tumor","delta_tumor_minus_normal"),"164","normal_support_S","normal_support_R")]:
            for h in z.itertuples():
                for field in metrics:
                    if field=="delta_tumor":
                        s,r=h.tumor_support_S,h.tumor_support_R
                    elif field=="delta_tumor_minus_normal":
                        s,r=f"T={h.tumor_support_S}|N={h.normal_support_S}",f"T={h.tumor_support_R}|N={h.normal_support_R}"
                    else: s,r=getattr(h,ss),getattr(h,rs)
                    entry(f"old_CRC_{h.donor}_{m}_{field}",f0,f"{h.donor}/{m}/{VERSION}/{field}","GSE294559",h.donor,
                          "tumour and adjacent normal PDO" if f0==TBL_B else "tumour PDO, same nuclei",m,ver,
                          "chromVAR Z" if field=="same_ATAC_Z_M2" else "mean log1p(CP10k)",field,getattr(h,field),None,1,s,r)
        for key,num,tab,cond in [("ATAC_positive",8,TBL_A,"same_ATAC_Z_M2 > 0"),("normal_positive",9,TBL_B,"delta_normal > 0"),
                                  ("T_N_positive",8,TBL_B,"delta_tumor > 0 and delta_normal > 0")]:
            entry("old_"+key+m,tab,f"{SIG}/{VERSION}/{m}: {cond}","GSE294559","P001-P009","matched CRC PDO",m,164 if tab==TBL_B else "MA0024.3","donors",key,num,num,9)
    concord=a.pivot(index="donor",columns="method",values=["same_RNA_M2","same_ATAC_Z_M2"]).gt(0).all(axis=1)
    assert concord.sum()==7
    entry("old_double_modality_both_methods",TBL_A,"both methods, 164, same_RNA_M2>0 and same_ATAC_Z_M2>0","GSE294559","|".join(concord.index[concord]),"tumour PDO","both","164 + MA0024.3","donors","four positive estimates",7,7,9)
    for h in t[t.n_types.gt(0)].itertuples():
        entry("P006_"+h.method,TYPES/"tables/donor_positions.csv",f"{h.unit_id}/{h.method}","GSE294559",h.donor,"adjacent normal PDO, absorptive",h.method,164,"mean log1p(CP10k)","same_nuclei_M1",h.same_nuclei_M1,None,1,h.final_S,h.final_R)
    assert len(t)==36 and not t.n_types.ge(2).any()
    entry("composition",TYPES/"tables/donor_positions.csv","n_types >= 2, all 36","GSE294559","P001-P009","18 PDO cultures","both",164,"positions","composition estimable",0,0,36)
    pair=TYPES/"tables/paired_tumor_normal_type_scope.csv"
    pairs=read(pair)
    for m in METHODS:
        assert pairs[pairs.method.eq(m)].pair_status.eq("HOLD").all()
        entry("typed_pairs_"+m,pair,f"{m}/pair_status","GSE294559","P001-P009","paired PDO",m,164,"donors","comparable typed pairs",0,0,9)
    ov=TYPES/"tables/method_support_overlap.csv"
    sh=read(ov).query("donor=='P006' and tissue=='normal' and scope=='retained_same_type'").iloc[0]
    assert sh.shared_n==466
    entry("P006_shared",ov,"P006/normal/retained_same_type","GSE294559","P006","normal PDO","both",164,"nuclei","shared between methods",466,466,sh.union_n)
    with closing(sqlite3.connect(SOURCE_DB.resolve().as_uri()+"?mode=ro",uri=True)) as db:
        for name,n in [("prior_0_of_24",24),("prior_0_of_9",9)]:
            statuses=pd.read_sql_query("SELECT classification FROM "+name,db)
            assert len(statuses)==n and statuses.classification.str.contains("not_qualified").all()
            entry(name,SOURCE_DB,name+" | all signature_id × program rows","historical screens","original eligibility","original screened programmes","original","as archived","screened candidates","passed",0,0,n)
    background=CYCLE/"tables/crc_background_summary.csv"
    for h in selected(background).itertuples():
        assert h.n_valid==199 and h.n_reaches_actual==0
        entry("background_"+h.method,background,f"GSE294559/{SIG}/{h.method}","GSE294559","P001-P009","tumour PDO",h.method,164,"gene sets","matched control sets reaching observed oriented mean",0,0,199)
    write(TAB/"prior_evidence_keys.csv",ledger)
    maintext=f"""# R3｜伊立替康表达分组反复对应细胞周期状态

在六项研究的 42 个登记供者位置中，原 UCell 和 Beyondcell 分组有相同的 38 位供者可比较。保留同一批可评培养单位与各法内部相同的入模细胞，去除全部 11 条药物签名输入后，两法各有 37/38 位供者的高分组周期 RNA 高于低分组。每个研究内两法的供者等权均值均为正。结直肠肿瘤来源类器官 P005 的差接近零，方向略负（UCell −0.0021，Beyondcell −0.0040）。下表按研究给出正向／可评供者与研究内均值。差为高分减低分，单位为 164 个基因平均 log1p(CP10k)。[数字及原表行键](../../tables/prior_evidence_keys.csv)

| 研究与培养模型 | RNA 测量 | 登记供者 | UCell | Beyondcell |
| --- | --- | ---: | ---: | ---: |
{chr(10).join(lines)}

在 GSE294559 的九位结直肠肿瘤 PDO 供者中，沿用每法原组别、在相同的核上同时校正 RNA 和 ATAC 深度，E2F 样模体所在开放峰的 chromVAR Z 差两法各有 8/9 位为正，供者等权均值分别为 +0.2093 和 +0.2493。七位供者在两个方法中均同时呈现正向 RNA 和开放差。P005 的同核 RNA 差接近零而开放差为正。P008 的 RNA 差为正，开放差为 −0.0171 和 −0.0259。同一批肿瘤核上的表达量与检出率匹配背景中，两法均有 0/199 组达到真实周期基因的平均定向差。[同核分母与效应](../../../r3_irinotecan_crc_multiome_20261120/tables/A_donor_effects.csv) · [背景对照](../../../r3_cycle_overlap_and_controls_20261120/tables/crc_background_summary.csv)

同一九位供者的邻近正常来源 PDO 在各自培养物内独立评分。两法各有 9/9 位正常侧呈正向周期差，8/9 位在肿瘤和正常侧均呈正向。肿瘤减正常的配对差等权均值为 −0.0510（UCell）和 −0.0447（Beyondcell）。这些资料把反复出现的表达状态定位到患者来源培养模型，并显示该状态也见于邻近正常来源培养物。[配对供者与两侧分母](../../../r3_irinotecan_crc_multiome_20261120/tables/B_paired_donor_effects.csv)
"""
    md(V1/"Results.md",maintext)
    md(V1/"Methods.md","""# Methods｜伊立替康表达分组与周期

按研究、供者和培养单位使用已冻结的 GDSC 伊立替康 sig-20898。UCell 和 Beyondcell 分别按每个培养物本方法有效分数的严格上下四分位划分 S 和 R。保留中间、边界并列、不可分类及未评分标签。培养物内用组别和总 RNA UMI 的 log1p 深度三自由度自然样条估计 S−R。共同深度范围取两尾各自第 5–95 百分位区间的交集，两端各至少 100 个可比细胞或核。要求混合分箱、样条秩和组别可辨识通过原门槛。在供者内等权合并合格培养单位，再对研究内供者等权。主结局为 164 个固定周期基因的平均 log1p(CP10k)。312 基因版在同核、同组、同设计上比较。供者至少六位给出以供者为抽样单位的 20,000 次描述性 bootstrap 区间，至少三位给出逐供者留一。[原模型](../../../cross_cancer_state_refinement_20261110/support_lib.R) · [供者原表](../../../r3_cycle_overlap_and_controls_20261120/tables/r3_cycle_donor_pairs.csv)

六项研究分别包含 Krieger 胰腺导管腺癌上皮 PDO 全细胞、GSE173278 原发第一代 Matrigel 胶质母细胞瘤外植体全细胞、GSE297148 HCMI 胰腺腺癌相关 PDO 核、GSE185214 未暴露 CAR-T 的 0 天悬浮胶质母细胞瘤类器官全细胞、GSE214295 胰胆管混合 PDO 全细胞（两位 PDAC、一位胆管癌，逐模型组织学待核），以及 GSE294559 结直肠肿瘤 PDO 核。GSE173278 同一供者可有多个培养单位。结直肠两种来源的初始扩增条件不同，随后均使用分化培养基。[研究资格](../../../r3_crc_and_manuscript_20261120/tables/study_qualification.csv) · [原研究](https://pubmed.ncbi.nlm.nih.gov/40847690/)

结直肠同核检查使用作者去重 ATAC 片段在共同 hg38 峰上的既有计数、固定 JASPAR E2F1 MA0024.3 位点及经 GC 和覆盖匹配背景校正的 chromVAR Z。在同一供者的同一批合格核上，使用 RNA UMI 与可用 ATAC 片段两个三自由度深度样条，分别拟合周期 RNA 和开放差。邻近正常来源 PDO 单独评分和拟合原 RNA 模型，再按供者配对。患者是比较单位。[同核与配对原方案](../../../r3_irinotecan_crc_multiome_20261120/protocol.json)""")
    md(V1/"Discussion.md","""# Discussion｜跨培养模型的周期表达关联

伊立替康表达分组在胰腺、脑肿瘤和结直肠培养模型中反复伴随周期 RNA 差异。结直肠同核的 E2F 样位点开放提供另一种测量，P005 和 P008 则显示两种读数在个别供者可分离。正常来源培养物也出现同方向的周期关联。供者内配对保留了来源、培养条件、细胞组成和测量差异带来的解释限制。模体开放可由 E2F 家族共享序列产生，直接结合、调控因果与实测药效需要各自的证据。

本节是已知 RNA 结果之后的定向探索。初轮药物×程序筛选中 0/24 满足既定跨研究门槛，后续非周期候选中 0/9 满足其全部门槛。实际药效验证的证据等级沿用原实测对照。高低分组描述培养物内相对表达状态，两种评分共享细胞和 RNA 测量。[历史门槛及来源](../../tables/prior_evidence_keys.csv)""")
    md(V1/"补充_P006.md","""# 补充结果｜P006 邻近正常 PDO 的吸收型上皮

用独立正常类器官参考推定上皮类型后，只有 P006 一位供者的邻近正常培养物满足同类型深度与两尾支持。UCell 的原全培养物差为 +0.0560，换为吸收型上皮的 154 个高分、543 个低分核后为 +0.0344。Beyondcell 由 +0.0593 变为 +0.0403（119 个高分、596 个低分核）。两法共享 466 个入模核。每法只有一个可比类型，权重为 1。换核后的降幅为 0.0216 和 0.0190。组成贡献 0/36 个位置可估，肿瘤／正常同类型配对两法各 0/9 位可估。[逐供者原表](../../../r3_crc_irinotecan_celltypes_20261123/tables/donor_positions.csv) · [权重](../../../r3_crc_irinotecan_celltypes_20261123/tables/type_weights.csv) · [资料缺口](../../../r3_crc_irinotecan_celltypes_20261123/资料核查与HOLD.md)""")
    files=[V1/f for f in ("Results.md","Methods.md","Discussion.md","补充_P006.md")]+[TAB/"prior_evidence_keys.csv"]
    save(ck,{"time":now(),"phase":"existing evidence only; before new comparisons","artifacts":[receipt(p) for p in files],
            "source_tables":[receipt(f) for f in (ROSTER,DONOR,UNIT,TBL_A,TBL_B,SOURCE_DB,t_path(),pair,ov,background)]})
    event("first_review_delivered","Initial stand-alone R3 and key-denominator ledger before new estimates",["scientific-writing"])
    print("INITIAL_REVIEW_READY",len(ledger),len(q),len(ids[0]))

def t_path():
    return TYPES/"tables/donor_positions.csv"

if __name__=="__main__": main()
