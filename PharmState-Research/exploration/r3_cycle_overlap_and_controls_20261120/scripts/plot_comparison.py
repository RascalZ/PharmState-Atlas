"""One paired-cycle and matched-reference comparison figure."""
from common import *
from summarize_pairs import DONORS, SUMMARY as PAIRED_SUMMARY
from evaluate_controls import SUMMARY as BACKGROUND_SUMMARY, DRAW

sys.path.insert(0,str(PRIOR/"inputs/plot_dependencies"))
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

COLORS = {"ucell_signed":"#12617d","bcs":"#ab4a20"}
OFFSETS = {"ucell_signed":-.17,"bcs":.17}
LABELS = {"ucell_signed":"UCell","bcs":"Beyondcell"}
INK = "#1a2933"
GRID = "#dce4e9"
SHADE = "#e8eff3"
SIGS = ("sig-21304","sig-20898","sig-21426")
TITLES = ("Erlotinib","Irinotecan","Oxaliplatin")


def base(ax):
    ax.spines[["top","right","left"]].set_visible(False)
    ax.spines["bottom"].set_color("#9eaab1")
    ax.set_axisbelow(True)
    ax.grid(axis="x",color=GRID,linewidth=.6)
    ax.tick_params(length=3,color="#8e9da7",pad=4)


def letter(ax,ch):
    ax.text(-.035,1.045,ch,transform=ax.transAxes,ha="right",va="bottom",fontweight="bold",color=INK)


def paired_panel(ax,j,d,s,bound):
    sig = SIGS[j]
    letter(ax,chr(ord("A")+j))
    base(ax)
    ax.axvspan(-.01,.01,color=SHADE,zorder=0)
    ax.axvline(0,color=INK,linewidth=.75,zorder=2)
    ax.set_ylim(len(STUDIES)-.52,-.48)
    ax.set_yticks(range(len(STUDIES)),[STUDY_DISPLAY[k][0] for k in STUDIES] if j==0 else [""]*len(STUDIES))
    ax.tick_params(axis="y",length=0)
    ax.yaxis.grid(color=GRID,linewidth=.55)
    ax.set_xlim(-bound,1.25*bound)
    ax.set_xticks([-0.3,-0.2,-0.1,0,.1,.2,.3])
    ax.set_title(TITLES[j],loc="left",fontweight="bold")
    ax.set_xlabel("Signed cycle M1 S−R\n(mean log1p(CP10k))")
    for i,ds in enumerate(STUDIES):
        rr = d[d.dataset_id.eq(ds)&d.signature_id.eq(sig)]
        for m in METHODS:
            r = s.loc[ds,sig,m]
            color = COLORS[m]
            y = i+OFFSETS[m]
            xs = rr[rr.method.eq(m)&rr.paired_status.eq("PAIRED")].sort_values("donor_id")
            for p,k in zip(xs.itertuples(),np.linspace(-.068,.068,len(xs))):
                ax.plot([p.effect_312_paired,p.effect_164_paired],[y+k,y+k],linewidth=.8,
                        color=color,alpha=.22,zorder=1,solid_capstyle="round")
            if r.paired:
                ax.plot([r.mean_312_paired,r.mean_164_paired],[y,y],linewidth=1.4,color=color,zorder=3)
                ax.plot(r.mean_312_paired,y,marker="o",markeredgecolor=color,markerfacecolor="white",
                        markersize=5.6,linestyle="none",mew=1.1,zorder=4)
                ax.plot(r.mean_164_paired,y,marker="D",color=color,markeredgecolor="white",mew=.45,
                        markersize=5.6,linestyle="none",zorder=5)
            ax.text(1.20*bound,y,f"{int(r.paired)}/{int(r.registered)}",ha="right",va="center",
                    fontsize=7.0,color=color)


def background_panel(ax,j,d,s,low,high):
    sig = SIGS[j]
    base(ax)
    letter(ax,chr(ord("D")+j))
    ax.axvline(0,color=INK,linewidth=.75,zorder=2)
    ax.set_ylim(1.45,-.45)
    ax.set_yticks([0,1],[LABELS[m] for m in METHODS] if j==0 else ["",""])
    ax.tick_params(axis="y",length=0)
    ax.set_xlim(low,high)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.set_xlabel("CRC · cycle M1 in expected direction")
    for i,m in enumerate(METHODS):
        z = s.loc[CRC,sig,m]
        x = d[d.signature_id.eq(sig)&d.method.eq(m)&d.status.eq("ESTIMABLE")].sort_values("draw_id")
        color = COLORS[m]
        if len(x):
            jitter = np.random.default_rng(417+i).uniform(-.125,.125,len(x))
            ax.scatter(x.oriented_mean,i+jitter,s=11,linewidth=0,color=color,alpha=.21,zorder=3)
            ax.plot([z.background_min_oriented,z.background_max_oriented],[i,i],color=color,lw=1,zorder=4)
            ax.plot(z.background_median_oriented,i,marker="|",markersize=13,color=color,linestyle="none",zorder=5)
            ax.plot(z.actual_oriented,i,marker="D",markersize=6.5,color=color,markeredgecolor="white",
                    markeredgewidth=.5,linestyle="none",zorder=6)
            label = f"{int(z.n_reaches_actual)}/{int(z.n_valid)} ≥ observed"
        else:
            label = "Background HOLD"
        ax.text(.98,i+.27,label,transform=ax.get_yaxis_transform(),va="center",ha="right",
                color=color,fontsize=7)


def main():
    frozen()
    donors = read(DONORS)
    pair = read(PAIRED_SUMMARY).set_index(SKEY,verify_integrity=True)
    bg = read(BACKGROUND_SUMMARY).set_index(SKEY,verify_integrity=True)
    draws = read(DRAW)
    bound = max(.325,1.06*float(donors[["effect_312_paired","effect_164_paired"]].abs().max().max()))
    all_values = pd.concat([bg.actual_oriented,draws.oriented_mean]).dropna()
    margin = (max(all_values.max(),0)-min(all_values.min(),0))*.085
    low,high = min(all_values.min(),0)-margin,max(all_values.max(),0)+margin
    plt.rcParams.update({"font.size":9,"text.color":INK,"axes.labelcolor":INK,"xtick.color":INK,
                         "ytick.color":INK,"pdf.fonttype":42})
    fig,axes = plt.subplots(2,3,figsize=(11,6.9),height_ratios=(2.1,1),layout="constrained")
    for j in range(3):
        paired_panel(axes[0,j],j,donors,pair,bound)
        background_panel(axes[1,j],j,draws,bg,low,high)
    keys = [
        Line2D([],[],marker="o",color=INK,markerfacecolor="white",linestyle="none",label="312 genes"),
        Line2D([],[],marker="D",color=INK,linestyle="none",label="164 genes / observed"),
        Line2D([],[],color="#7b8890",lw=1,alpha=.6,label="Donor pair"),
        Line2D([],[],marker=".",color="#7b8890",alpha=.6,linestyle="none",label="Matched gene set"),
        Patch(facecolor=SHADE,label="|S−R| < 0.01"),
    ]
    keys.extend(Line2D([],[],color=COLORS[m],lw=2.2,label=LABELS[m]) for m in METHODS)
    fig.legend(handles=keys,loc="outside lower center",ncol=7,fontsize=7.7,frameon=False,columnspacing=1.25)
    FIG.mkdir(exist_ok=True)
    pdf,png = [FIG/f"R3_cycle_comparison.{fmt}" for fmt in ("pdf","png")]
    fig.savefig(pdf,metadata={"Title":"R3 cycle-program comparison and CRC background",
                              "CreationDate":None,"ModDate":None})
    fig.savefig(png,dpi=300,facecolor="white")
    plt.close(fig)
    save(CHECK/"figure_sources.json",{"created_beijing":now(),"matplotlib":matplotlib.__version__,
        "dimensions_in":[11,6.9],"png_dpi":300,
        "inputs":attestation([DONORS,PAIRED_SUMMARY,BACKGROUND_SUMMARY,DRAW]),"outputs":attestation([pdf,png]),
        "shown_study_method_signature_rows":len(pair),"background_positions":len(bg)})
    event("comparison_figure","complete","One six-panel comparison figure exported with donor pairs and CRC references",("scientific-visualization",))
    print("COMPARISON_FIGURE",len(pair),len(bg))


if __name__=="__main__":
    main()
