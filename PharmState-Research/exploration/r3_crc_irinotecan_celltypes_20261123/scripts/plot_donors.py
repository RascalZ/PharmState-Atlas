"""Draw the 36 preserved donor positions with matched denominators and explicit missing estimates."""
import sys
from common import *

sys.path.append(str(EXP/"database_research_24h_20261119/inputs/plot_dependencies"))
import matplotlib as direct_check

FIG=TASK/"figures"
POINTS=FIG/"R3_irinotecan_celltype_donors_source.csv"

def source():
    v=read(TAB/"donor_positions.csv")
    v.insert(0,"point_id",v.donor+"_"+v.tissue+"_"+v.method)
    v["model_support_file"]="support/final_models/"+v.unit_id+".csv.gz"
    v["marker_original"]=v.original_B_164_M1
    v["marker_same_M1"]=v.same_nuclei_M1
    v["marker_own_weights"]=v.own_proportions_delta
    v["marker_common_weights"]=v.common_proportions_delta
    assert len(v)==36 and not v.point_id.duplicated().any()
    write(POINTS,v)
    w=read(TAB/"type_weights.csv")
    w.insert(0,"point_id",w.donor+"_"+w.tissue+"_"+w.method)
    write(FIG/"R3_irinotecan_celltype_donors_weights.csv",w)
    return v

def makeplot(v):
    direct_check.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    colours={"original":"#4b5c6d","same":"#b45415","own":"#147b6f","common":"#234b9f",
             "ink":"#25364b","line":"#dee4ed","hold":"#616772","p005":"#eef3f9"}
    styles=[
        ("marker_original","o",colours["original"],0.26,"Original M1"),
        ("marker_same_M1","s",colours["same"],0.065,"Same-nuclei M1"),
        ("marker_own_weights","^",colours["own"],-0.13,"Own type proportions"),
        ("marker_common_weights","D",colours["common"],-0.325,"Equalized type proportions*"),
    ]
    all_effects=v[[s[0] for s in styles]].to_numpy()
    xlo=min(np.nanmin(all_effects)-0.007,-0.014)
    xhi=max(np.nanmax(all_effects)+0.013,0.015)
    donors=[f"P{i:03d}" for i in range(1,10)]
    fig=plt.figure(figsize=(14.5,9.4),facecolor="white")
    g=fig.add_gridspec(2,5,width_ratios=[2.15,1.25,0.24,2.15,1.25],
        height_ratios=[1,1],left=.055,right=.987,bottom=.166,top=.800,wspace=.10,hspace=.30)
    fig.text(.055,.951,"Irinotecan score and cell-cycle RNA within epithelial types",
        color=colours["ink"],fontsize=20,weight="bold")
    fig.text(.056,.913,"GSE294559  •  Nine paired colorectal organoid donors  •  164-gene cycle program",
        color=colours["hold"],fontsize=11)
    fig.text(.072,.870,"Tumour-derived organoids",color=colours["ink"],fontsize=14,weight="bold")
    fig.text(.072,.846,"Epithelial subtype membership unavailable",color=colours["hold"],fontsize=10)
    fig.text(.549,.870,"Adjacent-normal-derived organoids",color=colours["ink"],fontsize=14,weight="bold")
    fig.text(.549,.846,"Exploratory labels from an external colon organoid reference",color=colours["hold"],fontsize=10)

    for i,(method,method_label) in enumerate(zip(METHODS,["UCell","Beyondcell"])):
        for j,tissue in enumerate(("tumor","normal")):
            k=0 if j==0 else 3
            ax=fig.add_subplot(g[i,k])
            numbers=fig.add_subplot(g[i,k+1],sharey=ax)
            z=v[v.tissue.eq(tissue)&v.method.eq(method)].set_index("donor").loc[donors].reset_index()
            p=list(range(9))
            ax.set_ylim(8.53,-.58)
            ax.set_xlim(xlo,xhi)
            ax.set_yticks(p,donors,fontsize=9)
            ax.tick_params(axis="both",length=0,pad=5,labelcolor=colours["ink"])
            ax.xaxis.set_major_locator(direct_check.ticker.MaxNLocator(nbins=5, steps=[1,2,2.5,5,10]))
            ax.axvspan(-.01,.01,facecolor="#eef0f1",zorder=0)
            ax.axhspan(3.53,4.48,facecolor=colours["p005"],zorder=.2)
            ax.axvline(0,color="#596778",lw=.8,zorder=1)
            ax.grid(axis="y",color=colours["line"],lw=.55,zorder=0)
            ax.set_title(f"{chr(65+2*i+j)}  {method_label}",loc="left",pad=9,color=colours["ink"],
                         fontsize=11,fontweight="bold")
            for ix,row in enumerate(z.itertuples(index=False)):
                if np.isfinite(row.marker_same_M1):
                    ax.plot([row.marker_original,row.marker_same_M1],[ix+styles[0][3],ix+styles[1][3]],
                            color="#a4aeb8",lw=1,zorder=2)
                for col,marker,c,dy,pretty in styles:
                    x=getattr(row,col)
                    if np.isfinite(x):
                        ax.scatter(x,ix+dy if np.isfinite(row.marker_same_M1) else ix,s=30,
                                   color=c,marker=marker,edgecolors="white",linewidths=.45,zorder=4)
            ax.spines[["top","left","right"]].set_visible(False)
            ax.spines["bottom"].set_color(colours["line"])
            numbers.set_xlim(0,1.07)
            numbers.tick_params(axis="y",left=False,labelleft=False)
            numbers.set_xticks([])
            for spine in numbers.spines.values(): spine.set_visible(False)
            numbers.axhspan(3.53,4.48,facecolor=colours["p005"],zorder=.2)
            numbers.grid(axis="y",color=colours["line"],lw=.55,zorder=0)
            heads=[(.10,"Original B"),(.48,"Typed in B"),(.86,"Final")]
            for x,lab in heads:
                numbers.text(x,1.017,lab,ha="center",transform=numbers.transAxes,
                             color=colours["ink"],fontsize=8,weight="bold")
            for ix,row in enumerate(z.itertuples(index=False)):
                values=[(row.original_B_S,row.original_B_R),
                        (row.B_reference_labelled_S,row.B_reference_labelled_R),(row.final_S,row.final_R)]
                for (x,_),(s,r) in zip(heads,values):
                    numbers.text(x*1.07,ix,f"{s:,}/{r:,}",ha="center",va="center",fontsize=8,
                        color=colours["ink"] if s+r else colours["hold"],fontweight="bold" if x==.86 and s+r else "normal")
    fig.text(.5,.119,"High − low  •  Mean gene log1p(CP10k)  •  Counts shown in S/R order",
             ha="center",color=colours["ink"],fontsize=10)
    legend=[Line2D([],[],marker=ma,color=c,label=pretty,ls="None",ms=6)
              for _,ma,c,_,pretty in styles]
    fig.legend(handles=legend,ncol=4,loc="lower center",bbox_to_anchor=(.5,.076),frameon=False,
               fontsize=9,handletextpad=.5,columnspacing=1.7)
    fig.text(.055,.048,"* Both P006 estimates use a single comparable type (absorptive). The equalized value is that same "
             "within-type estimate. Composition contribution is HOLD at all positions.",
             color=colours["hold"],fontsize=8.5)
    fig.text(.055,.028,"Blank type-effect markers indicate unavailable estimates. The vertical band marks |difference| < 0.01. "
             "The horizontal band identifies P005.",color=colours["hold"],fontsize=8.5)
    root=FIG/"R3_irinotecan_celltype_donors"
    fig.savefig(root.with_suffix(".pdf"),metadata={"Title":"Colorectal organoid irinotecan scores and cell-cycle RNA",
              "Creator":"Matplotlib"})
    fig.savefig(root.with_suffix(".png"),dpi=220)
    plt.close(fig)
    save(CHECK/"figure_export.json",{"displayed_positions":len(v),"axes":"2 origins by 2 scoring methods",
         "fonts":"Matplotlib DejaVu Sans","plot_software":direct_check.__version__,
         "actual_nonmissing_markers":{p:int(v[p].notna().sum()) for p,*_ in styles},
         "one_type_common_proportions_marker_means_within_type_only":True,
         "no_new_312_markers":True,"source":attest(POINTS),
         "exports":[attest(root.with_suffix(k)) for k in (".pdf",".png")]})

if __name__=="__main__":
    makeplot(source())
