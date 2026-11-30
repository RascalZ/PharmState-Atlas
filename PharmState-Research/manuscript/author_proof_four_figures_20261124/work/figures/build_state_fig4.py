"""Render Figure 4 from the archived event counts, line measurements and intervals."""
import csv
import hashlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


OUT = Path(__file__).resolve().parent
REPAIR = OUT.parents[3]
K = "exploration/branch_krieger_oxaliplatin_auc_20261123/tables/"
INPUTS = {
    "occurrence": ("exploration/database_research_6h_20261120/tables/figure2_actual_rates_source.csv",
                   "409dcc1213043a2d16ad813d3de32fae0fc25c469af30c34977c6cf92a153cb6"),
    "lines": (K + "donor_comparison.csv", "195a6feeb278f4082fdd35324d58e16bd6f0d241cc31bfec9b31d0125b020e1d"),
    "associations": (K + "associations.csv", "14b647f715e9047137c452201b753b4f5cfa3a1fb84f1840d3bf068e6143d1d4"),
}
METHODS = ("ucell_signed", "bcs")
METHOD_NAMES = {"ucell_signed": "UCell", "bcs": "Beyondcell"}
ENDPOINTS = ("proliferation_inhibition_AUC", "death_AUC")
ENDPOINT_NAMES = {"proliferation_inhibition_AUC": "增殖抑制", "death_AUC": "细胞死亡"}
WIDTH, HEIGHT = 165, 212  # mm at final print size
INK = "#203443"
MUTED = "#415761"
GRID = "#d9e2e4"
HIGH, LOW = "#174966", "#a34619"
U, B = "#145e6c", "#813f66"
STEM = OUT / "Fig4_oxaliplatin_state_response"


def load_input(key):
    name, expected = INPUTS[key]
    path = REPAIR / name
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, name
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        return [dict(source_file=name, source_row=reader.line_num, **row) for row in reader]


def export_rows(name, rows):
    with (OUT / name).open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def box(fig, x, top, width, height):
    return fig.add_axes([x/WIDTH, (HEIGHT-top-height)/HEIGHT, width/WIDTH, height/HEIGHT])


def text(fig, x, top, value, size=7.2, **kwargs):
    return fig.text(x/WIDTH, 1-top/HEIGHT, value, fontsize=size, va="top", **kwargs)


def rule(fig, x1, y, x2):
    fig.add_artist(Line2D([x1/WIDTH, x2/WIDTH], [1-y/HEIGHT]*2,
                          transform=fig.transFigure, lw=.55, color="#91a7ae"))


def marker_legend(fig, x, y, marker, edge, face, label):
    fig.add_artist(Line2D([x/WIDTH], [1-(y+1.3)/HEIGHT], marker=marker, linestyle="none",
                          transform=fig.transFigure, markersize=4.4, color=edge,
                          markerfacecolor=face, markeredgewidth=.8))
    text(fig, x+2.7, y, label, 7.3)


def panel(fig, letter, x, y, label):
    text(fig, x, y-.3, letter, 10, fontweight="bold")
    text(fig, x+5.1, y, label, 8.1, fontweight="bold")


def base_axes(ax):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#90a3a9")
    ax.spines["bottom"].set_linewidth(.55)
    ax.tick_params(axis="x", color="#84999f", length=2, width=.55, pad=1.6, labelsize=6.6)
    ax.tick_params(axis="y", length=0, pad=2, labelsize=6.8)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, linewidth=.55)


def occurrence_panel(fig, rows, cohort, method, letter, x, top):
    selected = [r for r in rows if (r["dataset_id"], r["method"]) == (cohort, method)]
    selected.sort(key=lambda r: r["donor_id"])
    is_krieger = cohort == "Krieger2021_PDAC"
    n_ok = sum(r["status"] == "ESTIMABLE_ACTUAL" for r in selected)
    cohort_label = "Krieger 胰腺 PDO 细胞" if is_krieger else "HCMI 胰腺 PDO 核"
    panel(fig, letter, x-12, top-5.4, f"{cohort_label} · {METHOD_NAMES[method]}  ({n_ok}/{len(selected)})")
    ax = box(fig, x, top, 60, 42 if is_krieger else 15)
    base_axes(ax)
    ax.set_xlim(-.7, 26)
    ax.set_xticks(range(0, 26, 5))
    ax.set_ylim(len(selected)-.55, -.55)
    labels = []
    for i, row in enumerate(selected):
        code = row["donor_id"].split("::")[1]
        label = code if is_krieger else code.split("-")[2]
        row["panel"] = letter
        row["plot_donor"] = label
        labels.append(label)
        if row["status"] != "ESTIMABLE_ACTUAL":
            assert (label, method) == ("p003", "ucell_signed")
            row["plot_flag"] = "HS"
            ax.text(25.5, i, "HS", ha="right", va="center", color=MUTED, fontsize=6.8)
            continue
        high, low = [100*float(row[k]) for k in ("S_fraction", "R_fraction")]
        for g, rate in (("S",high),("R",low)):
            assert abs(rate - 100*float(row["events_"+g])/float(row["n_"+g])) < 1e-10
        ax.plot([high,low], [i,i], lw=1.05, color="#90a3a9", zorder=2)
        ax.plot(high, i, marker="o", markersize=3.8, markeredgewidth=.4,
                color=HIGH, markeredgecolor="white", linestyle="none", zorder=3,
                gid=f"{letter}-{label}-high")
        ax.plot(low, i, marker="^", markersize=4.1, markeredgewidth=.7, color=LOW,
                markerfacecolor="white", linestyle="none", zorder=4, gid=f"{letter}-{label}-low")
        row["plot_flag"] = ""
        if row["model_status"] == "HOLD_conditional":
            assert min(int(float(row["events_"+g])) for g in ("S","R")) == 0
            row["plot_flag"] = "H0"
            ax.text(25.5, i, "H0", ha="right", va="center", color=MUTED, fontsize=6.6)
    ax.set_yticks(range(len(selected)),labels)


def assay_panel(fig, rows, endpoint, letter, x):
    panel(fig, letter, x-12, 128.8, ENDPOINT_NAMES[endpoint]+" AUC")
    ax = box(fig, x, 135.4, 60, 25.5)
    base_axes(ax)
    ax.spines["left"].set_visible(True)
    ax.spines["left"].set_color("#90a3a9")
    ax.spines["left"].set_linewidth(.55)
    ax.set_xlim(-2.4,25.6)
    ax.set_xticks([0,5,10,15,20,25])
    ax.tick_params(axis="y", labelsize=6.5, pad=1.6)
    if endpoint == "proliferation_inhibition_AUC":
        ax.set_ylim(-.022,.307)
        ax.set_yticks([0,.10,.20,.30], ["0","0.10","0.20","0.30"])
    else:
        ax.set_ylim(-.113,.106)
        ax.set_yticks([-.10,-.05,0,.05,.10], ["−0.10","−0.05","0","0.05","0.10"])
    ax.axhline(0, color="#a5b2b7", lw=.6, zorder=1)
    for row in rows:
        x1,x2 = (float(row[m+"_difference_pp"]) for m in METHODS)
        y = float(row[endpoint])
        name = row["pdo_id"]
        ax.plot([x1,x2],[y,y],lw=.65,color="#abbabe",zorder=2)
        ax.plot(x2, y, marker="s", markerfacecolor="none", markeredgecolor=B,
                markeredgewidth=.85, linestyle="none", markersize=4.5,
                zorder=4, gid=f"{letter}-{name}-bcs")
        ax.plot(x1, y, marker="o", color=U, markeredgewidth=0, linestyle="none",
                markersize=3.1, zorder=5, gid=f"{letter}-{name}-ucell")
        if name=="p100":
            ax.annotate(name, (x1,y), xytext=(1,3), textcoords="offset points",
                        fontsize=5.9, va="bottom", color=MUTED)


def fmt(value):
    return f"{float(value):.3f}".replace("-", "−")


def association_panel(fig, rows):
    panel(fig,"G",4.0,172.3,"共低比例差与单药 AUC 的 Spearman 相关")
    text(fig,124.2,173.0,"ρ  [95% 区间]",7.1,fontweight="bold")
    ax = box(fig,54,178,63,20)
    base_axes(ax)
    ax.set_xlim(-1,1)
    ax.set_xticks([-1,-.5,0,.5,1],["−1","−0.5","0","0.5","1"])
    ax.set_yticks([])
    ax.set_ylim(3.5,-.5)
    ax.axvline(0,ls=(0,(2,2)),lw=.85,color="#637780")
    by_key={(r["endpoint"],r["method"]):r for r in rows}
    for i,(e,m) in enumerate((e,m) for e in ENDPOINTS for m in METHODS):
        r=by_key[e,m]
        mid,lo,hi=[float(r[k]) for k in ("rho","bootstrap_95_lower","bootstrap_95_upper")]
        assert int(r["n_donors"])==11 and int(r["bootstrap_valid"])==20000 and lo<0<hi
        col = U if m=="ucell_signed" else B
        group=f"G-{e}-{m}"
        ax.plot([lo,hi],[i,i],color=col,lw=1.25,solid_capstyle="butt",gid=group+"-interval")
        for j,n in enumerate([lo,hi]):
            ax.plot([n,n],[i-.13,i+.13],color=col,lw=.8,gid=group+f"-cap{j}")
        ax.plot(mid,i,marker="o" if m=="ucell_signed" else "s",markersize=4.4,
                markerfacecolor=col if m=="ucell_signed" else "white",
                markeredgewidth=.9,markeredgecolor=col,linestyle="none",gid=group+"-rho")
        fig.text(4/WIDTH,1-(180.5+5*i)/HEIGHT,f"{ENDPOINT_NAMES[e]}  ·  {METHOD_NAMES[m]}",
                 va="center",fontsize=7.25)
        fig.text(123/WIDTH,1-(180.5+5*i)/HEIGHT,f"{fmt(mid)}  [{fmt(lo)}, {fmt(hi)}]",
                 va="center",fontsize=6.95)
    text(fig,4,205.2,"E、F 连线连接同一株的两法结果。G 横线为 20,000 次供者配对重抽样的 95% 区间，四项均跨零。",7.1,color=MUTED)


def main():
    occurrence = [r for r in load_input("occurrence") if r["version"]=="fixed_full"]
    lines = load_input("lines")
    associations = [r for r in load_input("associations") if r["analysis_set"]=="common_11"]
    assert len(occurrence)==32 and sum(r["status"]=="ESTIMABLE_ACTUAL" for r in occurrence)==31
    assert all((r["EMT_genes"],r["hypoxia_genes"],r["apoptosis_genes"])==("194","190","159") for r in occurrence)
    assert len(lines)==len({r["pdo_id"] for r in lines})==11
    assert all(r["exposure_hours"]=="72" and r["pdo_id"]!="p003" for r in lines)
    assert len(associations)==4

    style={"font.family":"Microsoft YaHei","font.size":7.5,"text.color":INK,
           "xtick.color":MUTED,"ytick.color":MUTED,"axes.labelcolor":INK,
           "figure.facecolor":"white","axes.facecolor":"white","svg.fonttype":"none",
           "pdf.fonttype":42,"svg.hashsalt":"ODRP-Fig4-20261124"}
    with plt.rc_context(style):
        fig=plt.figure(figsize=(WIDTH/25.4,HEIGHT/25.4))
        text(fig,4,2.2,"图 4   奥沙利铂签名分组与类器官单药反应",12.5,fontweight="bold")
        rule(fig,4,10,161)
        text(fig,4,12.6,"完整 159 基因凋亡程序",9.9,fontweight="bold",color=HIGH)
        text(fig,4,18.4,"组内间质样、缺氧、凋亡三项评分共低的细胞或核（%）",7.8)
        marker_legend(fig,110.5,15.1,"o",HIGH,HIGH,"签名高组")
        marker_legend(fig,139,15.1,"^",LOW,"white","签名低组")
        for dataset, method, letter, x, y in [
            ("Krieger2021_PDAC","ucell_signed","A",16,30),
            ("Krieger2021_PDAC","bcs","B",99,30),
            ("GSE297148","ucell_signed","C",16,87),
            ("GSE297148","bcs","D",99,87),
        ]:
            occurrence_panel(fig,occurrence,dataset,method,letter,x,y)
        text(fig,4,107,"H0 表示一组零事件，保留实际比例。HS 表示共同支持不足。连线连接同一供者的高、低组。",7.05,color=MUTED)
        rule(fig,4,112.8,161)
        text(fig,4,115.2,"去除 GPX1 的 158 基因凋亡程序",9.9,fontweight="bold",color=U)
        text(fig,4,121.3,"Krieger 两法共同可评的 11 株 PDO，72 小时奥沙利铂单药实测",7.5)
        marker_legend(fig,112.3,120.9,"o",U,U,"UCell")
        marker_legend(fig,138.2,120.9,"s",B,"white","Beyondcell")
        for endpoint,letter,x in zip(ENDPOINTS,("E","F"),(16,99)):
            assay_panel(fig,lines,endpoint,letter,x)
        text(fig,82.5,165.7,"三程序共低比例差（签名高组减低组，百分点）",7.3,ha="center")
        association_panel(fig,associations)
        for ext,md in ((".svg",{"Date":None}),(".pdf",{"CreationDate":None,"ModDate":None}),(".png",{})):
            fig.savefig(STEM.with_suffix(ext),dpi=350,metadata={"Title":"图 4　奥沙利铂签名分组与单药反应",**md})
        plt.close(fig)
    export_rows("Fig4ABCD_source.csv",occurrence)
    export_rows("Fig4EF_source.csv",lines)
    export_rows("Fig4G_source.csv",associations)


if __name__=="__main__":
    main()

