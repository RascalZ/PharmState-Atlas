"""Render Supplementary Figure S16 from the frozen donor and assay tables."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, FormatStrFormatter
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "manuscript"
CASE = ROOT / "case"
COLORS = {"depth": "#456b88", "depth_cycle": "#a44b34"}
LABELS = {"depth": "RNA depth", "depth_cycle": "RNA depth + cycle"}
STUDIES = [("krieger", "Pancreatic PDOs", 12), ("gse294559", "Colorectal PDOs", 9)]


def main():
    FIG.mkdir(exist_ok=True)
    donor = pd.read_csv(CASE/"donor_effects.csv").query("geneset == 'primary'")
    studies = pd.read_csv(CASE/"study_effects.csv").query("geneset == 'primary'")
    pairs = pd.read_csv(CASE/"auc_pairs.csv")
    # Each point in the two biological cohorts has its own native donor key.
    source = donor.merge(pairs[["study","unit","auc","source_row"]],on=["study","unit"],how="left",validate="many_to_one")
    source["assay_table"] = np.where(source.study.eq("krieger"), "measured_responses_pilot12.csv", "")
    source["effect_unit"] = "mean log1p(CP10k), high minus low"
    pairs = pairs.dropna(subset=["effect", "auc"])
    source.to_csv(FIG/"图S16_逐点来源.csv",index=False,encoding="utf-8-sig")
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.7,"axes.spines.right":False,
        "axes.spines.top":False,"axes.labelcolor":"#23323c","xtick.color":"#35434e",
        "ytick.color":"#35434e","axes.edgecolor":"#a5aeb6","pdf.fonttype":42})
    fig, grid = plt.subplots(2,2,figsize=(8.1,6.9),layout="constrained")
    for (key,name,registered),ax,letter in zip(STUDIES,grid[0],["A","B"]):
        rows = donor[donor.study==key].pivot(index="donor",columns="model",values="effect").dropna().sort_index()
        ax.axvline(0,color="#8a9399",lw=.7,ls="--",zorder=0)
        for i,(label,row) in enumerate(rows.iterrows()):
            ax.plot([row.depth,row.depth_cycle],[i,i],color="#8a9399",lw=1)
        for m,symbol in (("depth","o"),("depth_cycle","D")):
            ax.scatter(rows[m],np.arange(len(rows)),s=31,marker=symbol,zorder=3,color=COLORS[m],
                facecolors="white" if m=="depth" else COLORS[m],linewidths=1.4)
        ax.set_yticks(range(len(rows)),rows.index)
        ax.set_ylim(len(rows)-.55,-.5)
        ax.set_xlim(-.012,.022)
        ax.set_xticks([-.01, 0, .01, .02])
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_title(f"{letter}   {name}  ({len(rows)}/{registered} donors)",loc="left",fontweight="bold")
        ax.set_xlabel("High − low DNA repair expression")
    ax = grid[1,0]
    ax.axvline(0,color="#8a9399",lw=.7,ls="--")
    for j,(study,title,_) in enumerate(STUDIES):
        for off,model,marker in [(-.12,"depth","o"),(.12,"depth_cycle","D")]:
            row=studies[(studies.study==study)&(studies.model==model)].iloc[0]
            ax.plot([row.ci_low,row.ci_high],[j+off]*2,color=COLORS[model],lw=1.5)
            ax.scatter(row["mean"],j+off,color=COLORS[model],facecolors="white" if model=="depth" else COLORS[model],marker=marker,zorder=3,s=32)
    ax.set_yticks([0,1],["Pancreatic","Colorectal"])
    ax.set_ylim(1.6,-.6)
    ax.set_xlim(-.012,.022)
    ax.set_xticks([-.01, 0, .01, .02])
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_xlabel("Mean contrast and 95% donor bootstrap interval")
    ax.set_title("C   Donor-weighted mean",loc="left",fontweight="bold")
    handles=[Line2D([],[],marker=sy,ls="",color=COLORS[k],markerfacecolor="white" if k=="depth" else COLORS[k],label=LABELS[k])
             for k,sy in [("depth","o"),("depth_cycle","D")]]
    ax.legend(handles=handles,loc="lower left",frameon=False,ncol=1,fontsize=8)
    ax=grid[1,1]
    ax.axvline(0,color="#8a9399",lw=.7,ls="--")
    ax.scatter(pairs.effect,pairs.auc,color=COLORS["depth_cycle"],s=34,marker="D")
    for row in pairs.itertuples():
        ax.annotate(row.donor,(row.effect,row.auc),xytext=(5,5),textcoords="offset points",fontsize=8)
    ax.margins(x=.28,y=.24)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    ax.set_xlabel("DNA repair contrast after depth + cycle adjustment")
    ax.set_ylabel("72 h proliferation inhibition AUC")
    ax.set_title(f"D   Paired irinotecan assay  (n = {len(pairs)} PDOs)",loc="left",fontweight="bold")
    fig.savefig(FIG/"图S16_DNA修复与实测药敏.pdf")
    fig.savefig(FIG/"图S16_DNA修复与实测药敏.png",dpi=300)
    plt.close(fig)


if __name__=="__main__":
    main()

