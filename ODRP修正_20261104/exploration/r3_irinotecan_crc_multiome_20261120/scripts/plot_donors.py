"""Draw donor-level source-linked R3 figures as vector PDF and PNG."""
from common import *
from summarize import A,B,SUMMARY

sys.path.insert(0,str(PRIOR/"inputs/plot_dependencies"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

FIG = TASK/"figures"
DS = [f"P{i:03}" for i in range(1,10)]
LAB = {"ucell_signed":"UCell","bcs":"Beyondcell"}
BLUE = "#1B608E"
TEAL = "#087D71"
ORANGE = "#A75020"
TEXT = "#182D3A"
GRAY = "#657680"
SOFT = "#EAF1F4"
PEARL = "#F6F7F8"

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.labelcolor":TEXT,
                     "text.color":TEXT,"xtick.color":GRAY,"ytick.color":TEXT,
                     "figure.facecolor":"white","pdf.fonttype":42,"axes.unicode_minus":True})


def spans(values,lo=None,hi=None):
    v = np.asarray(values,dtype=float).ravel()
    v = v[np.isfinite(v)]
    low,high = (min(0,v.min()),max(0,v.max())) if len(v) else (-.1,.1)
    margin = max(.007,.085*(high-low))
    return min(-margin,low-margin,lo or 0),max(margin,high+margin,hi or 0)


def axis(ax,limits,shown,near_band=False):
    ax.set_xlim(*limits)
    ax.set_ylim(9.45,-2.03)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.set_yticks(range(9),DS if shown else [""]*9)
    ax.tick_params(axis="both",which="both",length=0,pad=5)
    ax.spines[:].set_visible(False)
    if near_band:
        ax.axvspan(-.01,.01,facecolor=SOFT,alpha=.96,zorder=0)
    ax.axhspan(3.55,4.45,color="#EDF3F5",alpha=.83,zorder=0)
    ax.vlines(0,-1.48,9.45,color="#607580",lw=.9,zorder=1)
    ax.axhline(-.59,color="#C7D4DA",lw=.8,zorder=1)
    for yy in np.arange(.5,8.6,1):
        ax.axhline(yy,color="#EDF1F3",lw=.55,zorder=0)
    if shown:
        ax.get_yticklabels()[4].set_fontweight("bold")


def interval(ax,summary,column,title):
    if summary.n==0:
        ax.text(.02,-1.14,"No estimable donors",transform=ax.get_yaxis_transform(),color=GRAY,
                ha="left",va="center",fontsize=8)
        return
    y = -1.13
    mean = summary["mean"]
    if pd.notna(summary.CI95_low):
        ax.plot([summary.CI95_low,summary.CI95_high],[y,y],color=column,lw=1.5,zorder=2)
        ax.plot([summary.CI95_low,summary.CI95_high],[y,y],linestyle="None",marker="|",ms=6,color=column)
    ax.scatter(mean,y,s=32,marker="D",c=column,zorder=3,edgecolor="white",linewidth=.65)
    ax.text(.02,-1.74,title.format(n=int(summary.n)),transform=ax.get_yaxis_transform(),
            color=GRAY,ha="left",va="center",fontsize=7.6)


def stats(s,branch,m,metric):
    q = s[s.branch.eq(branch)&s.version.eq(REDUCED)&s.method.eq(m)&s.metric.eq(metric)&s.donor_scope.eq("own")]
    assert len(q)==1
    return q.iloc[0]


def key_marker(mark,color,label,fill=True):
    return Line2D([],[],linestyle="",marker=mark,markeredgecolor=color,markerfacecolor=color if fill else "white",
                  markersize=5.5,label=label)


def scatter(ax,x,y,mark,color,fill=True):
    ax.scatter(x,y,marker=mark,s=33,linewidth=.95,edgecolor=color,facecolor=color if fill else "white",zorder=3)


def held(ax,y):
    ax.text(.98,y,"HOLD",transform=ax.get_yaxis_transform(),color=GRAY,fontsize=7.2,ha="right",va="center")


def counts_ax(ax,headers,d,cols,status,mode):
    ax.set_ylim(9.45,-2.03)
    ax.set_xlim(0,1)
    ax.axis("off")
    for pos,head in zip((.26,.74),headers):
        ax.text(pos,-1.1,head,ha="center",va="center",fontweight="bold",fontsize=8)
    for i,j in enumerate(d.itertuples(index=False)):
        if i==4:
            ax.axhspan(3.55,4.45,color="#EDF3F5",alpha=.83,zorder=0)
        ax.axhline(i+.5,color="#EDF1F3",lw=.55,zorder=0)
        for x,cc in zip((.26,.74),cols):
            a,b = (getattr(j,k) for k in cc)
            values = "—" if any(pd.isna(k) for k in (a,b)) or (mode=="A" and not getattr(j,status) and cc==cols[1]) else f"{int(a):,} / {int(b):,}"
            ax.text(x,i,values,ha="center",va="center",color=TEXT,fontsize=8)


def save_figure(fig,name):
    fig.savefig(FIG/(name+".pdf"),dpi=300,bbox_inches="tight",
                metadata={"Title":name.replace("_"," "),"Subject":"GSE294559, donor-level R3 follow-up"})
    fig.savefig(FIG/(name+".png"),dpi=240,bbox_inches="tight")
    plt.close(fig)


def plot_a(a,s):
    x = "R3_A_same_nucleus_irinotecan"
    keep = ["donor","method","GEX_gsm","ATAC_gsm","old_RNA_M1","same_RNA_M1","same_RNA_M2","same_ATAC_Z_M2",
            "old_RNA_M1_S","old_RNA_M1_R","n_joint_S","n_joint_R","joint_model_estimable","ATAC_status","reason",
            "RNA_log1p_UMI_low","RNA_log1p_UMI_high","ATAC_log1p_fragment_low","ATAC_log1p_fragment_high"]
    write(FIG/(x+"_source.csv"),a[keep])
    ci = s[s.branch.eq("A")&s.donor_scope.eq("own")]
    x1 = spans(np.concatenate([a[["old_RNA_M1","same_RNA_M1","same_RNA_M2"]].to_numpy().ravel(),
                               ci[ci.metric.eq("same_RNA_M2")][["CI95_low","CI95_high"]].to_numpy().ravel()]))
    x2 = spans(np.concatenate([a.same_ATAC_Z_M2.to_numpy(),ci[ci.metric.eq("same_ATAC_Z_M2")][
                                ["CI95_low","CI95_high"]].to_numpy().ravel()]))
    fig,acc = plt.subplots(2,3,figsize=(11.0,9.0),gridspec_kw={"width_ratios":[2.8,2.9,1.75]})
    fig.subplots_adjust(left=.09,right=.99,top=.85,bottom=.125,wspace=.16,hspace=.30)
    fig.text(.08,.968,"Irinotecan strata within colorectal tumour PDO nuclei",fontsize=18,fontweight="bold",va="top")
    fig.text(.08,.932,"Original GDSC sig-20898 groups  |  GSE294559  |  Nine registered donors",fontsize=9.5,
             va="top",color=GRAY)
    for row,(m,method) in enumerate(LAB.items()):
        dx = a[a.method.eq(m)].set_index("donor").loc[DS].reset_index()
        ar,at,ac = acc[row]
        axis(ar,x1,True,True)
        axis(at,x2,False)
        ar.text(.00,1.02,f"{'A' if row==0 else 'C'}   {method} · Cycle RNA (164 genes)",transform=ar.transAxes,
                fontweight="bold",fontsize=10,va="bottom")
        at.text(.00,1.02,f"{'B' if row==0 else 'D'}   {method} · E2F-motif accessibility",transform=at.transAxes,
                fontweight="bold",fontsize=10,va="bottom")
        for j,d in enumerate(dx.itertuples(index=False)):
            scatter(ar,d.old_RNA_M1,j-.16,"o",BLUE,False)
            if not d.joint_model_estimable:
                held(at,j)
                continue
            ar.plot([d.old_RNA_M1,d.same_RNA_M2],[j-.16,j+.17],lw=.74,color="#A7B4BA",zorder=2)
            ar.plot(d.same_RNA_M1,j,marker="|",linestyle="None",color=TEAL,markersize=6,zorder=3)
            scatter(ar,d.same_RNA_M2,j+.17,"s",BLUE)
            scatter(at,d.same_ATAC_Z_M2,j,"s",TEAL)
        interval(ar,stats(s,"A",m,"same_RNA_M2"),BLUE,"Joint RNA M2  ·  {n}/9")
        interval(at,stats(s,"A",m,"same_ATAC_Z_M2"),TEAL,"ATAC M2  ·  {n}/9")
        counts_ax(ac,("RNA M1","Joint M2"),dx,[("old_RNA_M1_S","old_RNA_M1_R"),("n_joint_S","n_joint_R")],
                  "joint_model_estimable","A")
        ac.text(.5,1.02,"Model S / R nuclei",transform=ac.transAxes,fontweight="bold",fontsize=10,ha="center")
        ar.set_xlabel("S−R, mean log1p(CP10k)")
        at.set_xlabel("S−R, chromVAR Z")
    fig.legend(handles=[key_marker("o",BLUE,"Original RNA M1",False),key_marker("|",TEAL,"RNA M1 on final nuclei"),
                        key_marker("s",BLUE,"RNA M2 on final nuclei"),key_marker("s",TEAL,"ATAC M2 on final nuclei"),
                        key_marker("D",GRAY,"Equal donor mean (95% bootstrap interval when ≥6)")],
               loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(.54,.017),fontsize=8)
    save_figure(fig,x)


def plot_b(b,s):
    x = "R3_B_tumour_normal_irinotecan"
    keep = ["donor","method","version","cycle_genes","tumor_GEX_gsm","normal_GEX","delta_tumor","delta_normal",
            "delta_tumor_minus_normal","tumor_support_S","tumor_support_R","normal_support_S","normal_support_R",
            "pair_is_estimable","pair_HOLD_reason","both_tissues_positive","pair_near_zero",
            "delta_tumor_minus_normal_flips_312_vs_164"]
    write(FIG/(x+"_source.csv"),b[keep])
    bb = b[b.version.eq(REDUCED)]
    ci = s[s.branch.eq("B")&s.donor_scope.eq("own")&s.version.eq(REDUCED)]
    x1 = spans(np.concatenate([bb[["delta_tumor","delta_normal"]].to_numpy().ravel(),
                               ci[ci.metric.ne("delta_tumor_minus_normal")][["CI95_low","CI95_high"]].to_numpy().ravel()]))
    x2 = spans(np.concatenate([bb.delta_tumor_minus_normal.to_numpy(),ci[ci.metric.eq("delta_tumor_minus_normal")][
                                ["CI95_low","CI95_high"]].to_numpy().ravel()]))
    fig,acc = plt.subplots(2,3,figsize=(11.0,9.0),gridspec_kw={"width_ratios":[2.8,2.9,1.75]})
    fig.subplots_adjust(left=.09,right=.99,top=.85,bottom=.125,wspace=.16,hspace=.30)
    fig.text(.08,.968,"Irinotecan-linked cycle RNA in paired colorectal PDOs",fontsize=18,fontweight="bold",va="top")
    fig.text(.08,.932,"Tumour and adjacent-normal tissue  |  164-gene cycle program  |  Nine registered donor pairs",
             fontsize=9.5,va="top",color=GRAY)
    for row,(m,method) in enumerate(LAB.items()):
        dx = bb[bb.method.eq(m)].set_index("donor").loc[DS].reset_index()
        ar,at,ac = acc[row]
        axis(ar,x1,True,True)
        axis(at,x2,False,True)
        ar.text(.00,1.02,f"{'A' if row==0 else 'C'}   {method} · Within-culture contrasts",
                transform=ar.transAxes,fontweight="bold",fontsize=10,va="bottom")
        at.text(.00,1.02,f"{'B' if row==0 else 'D'}   {method} · Paired contrast",
                transform=at.transAxes,fontweight="bold",fontsize=10,va="bottom")
        for j,d in enumerate(dx.itertuples(index=False)):
            scatter(ar,d.delta_tumor,j-.13,"o",BLUE)
            scatter(ar,d.delta_normal,j+.13,"^",ORANGE)
            if d.pair_is_estimable:
                ar.plot([d.delta_tumor,d.delta_normal],[j-.13,j+.13],lw=.75,color="#A7B4BA",zorder=2)
                scatter(at,d.delta_tumor_minus_normal,j,"s",TEAL)
            else:
                held(at,j)
        interval(at,stats(s,"B",m,"delta_tumor_minus_normal"),TEAL,"Paired donors  ·  {n}/9")
        counts_ax(ac,("Tumour","Normal"),dx,[("tumor_support_S","tumor_support_R"),("normal_support_S","normal_support_R")],
                  "pair_is_estimable","B")
        ac.text(.5,1.02,"Model S / R nuclei",transform=ac.transAxes,fontweight="bold",fontsize=10,ha="center")
        ar.set_xlabel("S−R, mean log1p(CP10k)")
        at.set_xlabel("Δ tumour minus Δ normal, mean log1p(CP10k)")
    fig.legend(handles=[key_marker("o",BLUE,"Tumour ΔT"),key_marker("^",ORANGE,"Adjacent-normal ΔN"),
                        key_marker("s",TEAL,"ΔT−ΔN"),key_marker("D",GRAY,"Equal donor mean (95% bootstrap interval when ≥6)")],
               loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(.54,.022),fontsize=8)
    save_figure(fig,x)


def main():
    frozen()
    FIG.mkdir(exist_ok=True)
    a,b,s = (read(p) for p in (A,B,SUMMARY))
    plot_a(a,s)
    plot_b(b,s)
    event("donor_figures","complete","Signed donor figures and exact plotting sources",
          ("scientific-visualization","matplotlib"))
    print("MULTIOME_DONOR_FIGURES",len(a),len(b))


if __name__=="__main__":
    main()
