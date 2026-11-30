"""Build the current study registry and both main-figure deliverables."""
from shutil import copyfile

from context import *

FIG = TASK/"figures"
QUAL = TABLE/"study_qualification.csv"
COLORS = ("#155781","#a64719")
MARKERS = ("o","^")
INK = "#1b2c38"
GRID = "#dbe4e9"

def qualify_studies(units, summary):
    prior = PRIOR/"tables/study_overview.csv"
    source = read(prior).set_index("dataset_id",verify_integrity=True)
    crc = read(TABLE/"crc_input_qualification.csv")
    qualified = crc.eligibility.isin(("PASS","PARTIAL"))
    # Main-input qualification, groupability and depth-eligible estimates are distinct.
    current = {"dataset_id":CRC,"n_registered_units":len(crc),"n_registered_donors":len(crc),
        "n_registered_cells_or_nuclei":crc.get("nuclei_native",pd.Series(dtype=float)).sum(min_count=1),
        "n_main_units":int(qualified.sum()),"n_main_donors":int(qualified.sum()),
        "n_main_cells_or_nuclei":int(crc.loc[qualified,"nuclei_positive_RNA"].sum()) if qualified.any() else None,
        "assay_scale":"author Cell Ranger ARC native Gene Expression integer UMI; single-nucleus",
        "qualified_use":"三条固定签名的研究内描述性 R3 对照，逐签名及方法复核共同深度支持",
        "boundary":"作者拆分的供者 RNA 导出，未重做基因型拆分。4 天为分化阶段时长。阴性或未知效应逐位置保留。",
        "original_source":GEO,"this_turn":" | ".join(f"{k}={int(crc.eligibility.eq(k).sum())}"
                                                     for k in ("PASS","PARTIAL","HOLD"))}
    effect_counts = summary[summary.version.eq(VERSION)]
    rows = []
    for study in (*STUDIES,"GSE141946","GSE202263","GSE120065"):
        row = current.copy() if study==CRC else source.loc[study].to_dict()
        paper_label,model,measure = STUDY_DISPLAY[study]
        row.update(dataset_id=study,display_short=paper_label,model=model,measurement=measure)
        s = effect_counts[effect_counts.dataset_id.eq(study)]
        if len(s):
            bounds = sorted(set(s.n_estimable_donors))
            extent = str(bounds[0]) if len(bounds)==1 else f"{bounds[0]}–{bounds[-1]}"
            row["effect_use"] = f"周期 M1 逐签名×方法 {extent}/{int(s.n_registered_donors.iloc[0])} 位可估"
        row["r3_units_with_any_M1"] = int(units.loc[units.dataset_id.eq(study)&units.version.eq(VERSION)&
                                                    units.effect.notna(),"unit_id"].nunique())
        row["r3_donors_with_any_M1"] = int(units.loc[units.dataset_id.eq(study)&units.version.eq(VERSION)&
                                                     units.effect.notna(),"donor_id"].nunique())
        row["r3_role"] = ("main" if row["r3_donors_with_any_M1"] else "HOLD") if study in STUDIES else (
            "HOLD" if study=="GSE120065" else "archived_context")
        row["n_author_mapped"] = (int(crc.identity_status.eq("AUTHOR_DONOR_EXPORT_VERIFIED").sum())
                                  if study==CRC else None)
        if study=="GSE214295":
            row.update(qualified_use="三份 PDO 的描述性 R3 及 158 基因 R4；PDAC 亚组与完整 159 版 HOLD",
                boundary="原文 2 位 PDAC、1 位胆管癌，GEO 泛称无法给 PDO001–003 指派组织学。仅 PDO 纳入；逐细胞恶性身份、临床既往治疗和精确传代未核。",
                original_source="https://pubmed.ncbi.nlm.nih.gov/38081505/",
                this_turn=loc(BASE/"GSE214295_组织学勘误.md"),
                data_access="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214295")
        else:
            row["data_access"] = GEO if study==CRC else ""
        rows.append(row)
    out = pd.DataFrame(rows)
    assert out.dataset_id.tolist()==list(STUDY_DISPLAY)
    write(QUAL,out)
    return out


def figure1(plan, donors, studies):
    sys.path.insert(0,str(PRIOR/"inputs/plot_dependencies"))
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    fig_studies = studies.loc[studies.r3_role.eq("main"),"dataset_id"].tolist()
    labels = studies.set_index("dataset_id").display_short
    source = donors.loc[donors.version.eq(VERSION)].copy()
    source["figure_inclusion"] = source.dataset_id.isin(fig_studies)
    source["study_display_short"] = source.dataset_id.map(labels)
    source["figure_study_order"] = source.dataset_id.map({k:i+1 for i,k in enumerate(fig_studies)})
    source["article_measurement"] = source.dataset_id.map(studies.set_index("dataset_id").measurement)
    p = TABLE/"figure1_source.csv"
    write(p,source)
    d = source[source.figure_inclusion]
    assert len(fig_studies)>=5 and len(d)>0
    bound = max(.1,float(d.own_effect.abs().max())*1.08)
    plt.rcParams.update({"font.size":9,"axes.labelcolor":INK,"text.color":INK,
                         "xtick.color":INK,"ytick.color":INK,"pdf.fonttype":42})
    fig,axes = plt.subplots(2,3,figsize=(10.7,7.35),layout="constrained")
    title_text = ("Erlotinib · expected −","Irinotecan · expected +","Oxaliplatin · expected +")
    membership = ("S_Jaccard_equal_unit","R_Jaccard_equal_unit")
    filled = []
    for j,sig in enumerate(plan["signatures"]):
        effect,overlap = axes[:,j]
        for a,letter in zip((effect,overlap),(chr(65+j),chr(68+j))):
            a.set_ylim(len(fig_studies)-.42,-.58)
            a.set_yticks(range(len(fig_studies)),[labels[s] if j==0 else "" for s in fig_studies])
            a.spines[["top","right"]].set_visible(False)
            a.spines[["left","bottom"]].set_color("#8d9ba4")
            a.set_axisbelow(True)
            a.grid(color=GRID,linewidth=.55)
            a.tick_params(length=3,color="#81909b")
            a.text(-.035,1.04,letter,transform=a.transAxes,ha="right",va="bottom",
                   fontweight="bold",clip_on=False)
        effect.axvspan(-.01,.01,color="#eaf0f4",zorder=1)
        effect.axvline(0,color=INK,linewidth=.7,zorder=2)
        effect.set_xlim(-bound,bound*1.31)
        effect.set_title(title_text[j],loc="left",fontweight="bold",fontsize=10)
        effect.set_xlabel("Depth-adjusted cycle S−R\n(mean log1p(CP10k))")
        overlap.set_xlim(-.035,1.22)
        overlap.set_xticks([0,.25,.5,.75,1])
        overlap.set_xlabel("Membership Jaccard")
        for i,study in enumerate(fig_studies):
            study_data = d[d.signature_id.eq(sig)&d.dataset_id.eq(study)]
            for method,c,mark,dodge in zip(METHODS,COLORS,MARKERS,(-.17,.16)):
                group = study_data[study_data.method.eq(method)].sort_values("donor_id")
                assert not group.empty
                y = i+dodge+np.linspace(-.042,.042,len(group))
                y_valid = group.own_effect.notna()
                effect.scatter(group.loc[y_valid,"own_effect"],y[y_valid],s=26,c=c,marker=mark,
                               edgecolors="white",linewidths=.35,alpha=.92,zorder=3)
                effect.text(bound*1.26,i+dodge,f"{y_valid.sum()}/{len(group)}",ha="right",
                            va="center",color=c,fontsize=7)
                filled.append({"dataset_id":study,"signature_id":sig,"panel":chr(65+j),
                     "measure":method,"points":int(y_valid.sum()),"registered":len(group)})
            for field,dodge,mark,color in zip(membership,(-.17,.16),("o","s"),("#344c62","#788351")):
                vals = group[field]
                y = i+dodge+np.linspace(-.042,.042,len(group))
                ok = vals.notna()
                overlap.scatter(vals[ok],y[ok],s=25,marker=mark,facecolors="none",
                                edgecolors=color,linewidths=.85,zorder=3)
                overlap.text(1.18,i+dodge,f"{ok.sum()}/{len(group)}",ha="right",va="center",
                             color=color,fontsize=7)
                filled.append({"dataset_id":study,"signature_id":sig,"panel":chr(68+j),
                     "measure":field,"points":int(ok.sum()),"registered":len(group)})
    keys = [Line2D([],[],marker=m,color=c,linestyle="none",label=l)
            for m,c,l in zip(MARKERS,COLORS,("UCell signed","Beyondcell"))]
    keys += [Line2D([],[],marker=m,color=c,markerfacecolor="white",linestyle="none",label=l)
             for m,c,l in zip(("o","s"),("#344c62","#788351"),("S membership","R membership"))]
    keys.append(Patch(facecolor="#eaf0f4",label="|S−R| < 0.01"))
    fig.legend(handles=keys,loc="outside lower center",ncol=5,frameon=False,fontsize=8)
    FIG.mkdir(exist_ok=True)
    pdf,png = [FIG/f"Fig1_cycle_and_membership.{s}" for s in ("pdf","png")]
    fig.savefig(pdf,metadata={"Title":"R3 cycle and membership","CreationDate":None,"ModDate":None})
    fig.savefig(png,dpi=300,facecolor="white")
    plt.close(fig)
    write(CHECK/"fig1_panel_counts.csv",filled)
    return [pdf,png,p]


def figure2():
    names = ("figures/Fig2_oxaliplatin_159_actual.pdf","figures/Fig2_oxaliplatin_159_actual.png",
             "tables/figure2_actual_rates_source.csv")
    receipts = []
    outputs = []
    for name in names:
        source,dest = BASE/name,TASK/name
        copyfile(source,dest)
        assert sha(source)==sha(dest)
        receipts.append({"file":loc(dest),"archive":loc(source),"sha256":sha(dest)})
        outputs.append(dest)
    save(CHECK/"figure2_unchanged_receipt.json",receipts)
    return outputs


def main():
    plan = frozen()
    files = [TABLE/(n+".csv") for n in ("r3_unit_evidence","r3_donor_total","r3_study_summary")]
    units,donors,summary = map(read,files)
    study = qualify_studies(units,summary)
    fig1 = figure1(plan,donors,study)
    fig2 = figure2()
    save(CHECK/"main_figure_receipt.json",{"outputs":attestation(fig1+fig2+[QUAL]),"inputs":attestation(files)})
    event("main_figures","complete","Figure 1 from exact study and donor tables; Figure 2 reproduced from the accepted 159-gene artifact",
          ("scientific-visualization",))


if __name__=="__main__":
    main()
