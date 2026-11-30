from common import *
import argparse
import sys

# Task-local packages are only used for rendering. Reuse the numerical runtime
# loaded by common.py for the input frames.
sys.path.insert(0,str(TASK/"inputs/plot_dependencies"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
from matplotlib import colormaps

p=argparse.ArgumentParser()
p.add_argument("--data",default=str(TABLE))
p.add_argument("--out",default=str(TASK/"figures"))
p.add_argument("--only",choices=["r3","all"],default="all")
a=p.parse_args()
DATA=Path(a.data).resolve()
OUT=Path(a.out).resolve()
OUT.mkdir(exist_ok=True,parents=True)
rc={"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,"axes.spines.right":False,
    "pdf.fonttype":42,"axes.labelcolor":"#1f2937","savefig.facecolor":"white",
    "xtick.color":"#374151","ytick.color":"#374151","axes.edgecolor":"#CBD5E1",
    "figure.facecolor":"white","path.simplify":False}
plt.rcParams.update(rc)
C={"ucell_signed":"#0072B2","bcs":"#D55E00","S":"#0072B2","R":"#CC79A7"}
MARK={"ucell_signed":"o","bcs":"D","S":"s","R":"^"}
NAMES={"ucell_signed":"UCell signed","bcs":"Beyondcell"}
STUDIES={
 PDAC:"Krieger · PDAC PDO", "GSE173278":"GSE173278 · GBM PDE",
 "GSE185214":"GSE185214 · new GBM GBO", "GSE297148":"GSE297148 · pancreatic models",
 "GSE141946":"GSE141946 · GBM GBO", "GSE202263":"GSE202263 · HGSC PDO",
 "GSE120065":"GSE120065 · CRC (HOLD)","GSE214295":"GSE214295 · independent pancreatic PDO",
}
SIGS=["sig-21304","sig-20898","sig-21426"]
NAME={"sig-21304":"Erlotinib","sig-20898":"Irinotecan","sig-21426":"Oxaliplatin"}
def table(name):
    return read(DATA/name)
def save(fig,name):
    for suf in ("png","pdf"):
        kw={"dpi":260} if suf=="png" else {"metadata":{"CreationDate":None,"ModDate":None}}
        fig.savefig(OUT/(name+"."+suf),**kw)
    plt.close(fig)
def tag(d):
    x=d.split("::")[-1]
    return x.split("-")[-2] if x.startswith("HCM-") else x
def method_legend():
    return [Line2D([],[],marker=MARK[m],color=C[m],linestyle="",label=NAMES[m],markersize=5) for m in METHODS]
def donutNA(ax,y,x):
    ax.text(x,y,"–",ha="center",va="center",color="#8A95A2",fontsize=7)

def r3():
    tab=table("r3_donor_pairs.csv")
    dslist=[PDAC,"GSE173278",HCMI,GBM]
    lens=tab.groupby("dataset_id").donor_id.nunique()
    sizes=[lens[d]+1.7 for d in dslist]
    fig=plt.figure(figsize=(15,11.2))
    gs=fig.add_gridspec(len(dslist),6,top=.831,bottom=.108,left=.11,right=.978,
                        hspace=.35,wspace=.21,height_ratios=sizes,width_ratios=[1.33,1]*3)
    fig.text(.055,.96,"Same cycle direction can select different cells",fontsize=20,weight="bold",color="#152737")
    fig.text(.055,.924,"Per-donor comparison within the same study and signature. Main strata and existing depth-adjusted M1.",
             fontsize=11,color="#374151")
    visible=tab[tab.dataset_id.isin(dslist)&tab.signature_id.isin(SIGS)]
    fcols=[m+"_effect_"+v+"_units" for m in METHODS for v in ("own","paired")]
    extreme=np.nanmax(np.abs(visible[fcols].to_numpy()))
    xbound=max(.31,1.1*extreme)
    for ri,d in enumerate(dslist):
        ds=tab[tab.dataset_id.eq(d)&tab.signature_id.isin(SIGS)]
        donors=sorted(ds.donor_id.unique())
        yy=np.arange(len(donors))
        for j,s in enumerate(SIGS):
            t=ds[ds.signature_id.eq(s)].set_index("donor_id").loc[donors]
            ax=fig.add_subplot(gs[ri,j*2])
            bx=fig.add_subplot(gs[ri,j*2+1])
            if j==0:
                bb=ax.get_position()
                fig.text(.055,bb.y1+.018,STUDIES[d]+"   ·   "+str(len(donors))+" registered donors",
                         fontsize=9.8,weight="bold",color="#152737")
            if ri==0:
                fig.text(ax.get_position().x0,.889,NAME[s],fontsize=11,weight="bold")
                fig.text(ax.get_position().x0,.868,"Cycle S−R",fontsize=9)
                fig.text(bx.get_position().x0,.868,"Cell overlap",fontsize=9)
            ax.axvline(0,c="#697683",ls="--",lw=.75,zorder=1)
            for k,row in enumerate(t.itertuples()):
                if k%2==0:
                    for xx in [ax,bx]:
                        xx.axhspan(k-.5,k+.5,color="#F3F6FA",zorder=0)
                both=row.n_units_with_both_effects>0
                pts=[]
                for m,dy in zip(METHODS,[-.14,.14]):
                    name=m+"_effect_"+("paired_units" if both else "own_units")
                    val=getattr(row,name)
                    pts.append(val)
                    if pd.notna(val):
                        ax.scatter(val,k+dy,marker=MARK[m],s=18,c=C[m] if both else "none",
                                   edgecolor=C[m],linewidth=.8,zorder=4)
                if both:
                    ax.plot(pts,[k-.14,k+.14],color="#A0AAB4",lw=.7,zorder=2)
                if np.isnan(pts).all():
                    donutNA(ax,k,.25)
                for h,dy in [("S",-.14),("R",.14)]:
                    xx=getattr(row,h+"_Jaccard_"+("paired_effect_units" if both else "equal_unit"))
                    if pd.notna(xx):
                        bx.scatter(xx,k+dy,c=C[h] if both else "none",marker=MARK[h],s=18,edgecolor=C[h],linewidth=.8)
                if np.isnan([row.S_Jaccard_equal_unit,row.R_Jaccard_equal_unit]).all():
                    donutNA(bx,k,.91)
            for xx in [ax,bx]:
                xx.set_ylim(len(donors)-.46,-.64)
                xx.set_yticks(yy)
                xx.tick_params(axis="y",length=0,pad=4,labelsize=8)
            ax.set_yticklabels([tag(q) for q in donors] if j==0 else [""]*len(yy))
            bx.set_yticklabels([""]*len(yy))
            ax.set_xlim(-xbound,xbound); ax.set_xticks([-.3,0,.3]); ax.tick_params(axis="x",labelsize=8)
            bx.set_xlim(-.03,1.03);bx.set_xticks([0,.5,1]); bx.tick_params(axis="x",labelsize=8)
            ax.set_xlabel("Mean log1p(CP10k)" if ri==len(dslist)-1 else "",fontsize=8)
            bx.set_xlabel("Intersection / union" if ri==len(dslist)-1 else "",fontsize=8)
    handles=method_legend()+[Line2D([],[],c=C[z],marker=MARK[z],linestyle="",label="Jaccard "+z,markersize=5) for z in ["S","R"]]
    fig.legend(handles=handles,ncol=4,loc="lower left",bbox_to_anchor=(.049,.041),frameon=False,fontsize=9)
    fig.text(.055,.032,"Filled points use units with both M1 effects. Open points use the available method units or original-group overlap. Dashes mark unavailable quantities.",fontsize=8)
    fig.text(.055,.015,"Original qualification counts: 0/24 initial and 0/9 additional. Donor-level source table includes original and common-support cell counts.",fontsize=8)
    save(fig,"Fig1_R3_paired_donor_effects_and_membership")

def explain_gbm():
    d=table("new_gbm_support_steps.csv")
    donors=sorted(d.donor_id.unique())
    fig=plt.figure(figsize=(13.3,5.7))
    ax=fig.add_axes([.06,.18,.50,.61])
    ax.axis("off")
    s=table("new_gbm_support_summary.csv")
    s=s.sort_values(["drug","method"],ascending=[True,False])
    srows=[[x.drug.title(),NAMES[x.method],str(x.registered),str(x.finite_at_least_400),str(x.grouped),str(x.depth_both_ge100),str(x.estimable)]
           for x in s.itertuples()]
    grid=ax.table(cellText=srows,colLabels=["Signature","Method","Registered","≥400 finite","S/R groups","≥100 S/R\nafter depth","M1"],cellLoc="center",loc="center",
                  colWidths=[.135,.17,.127,.14,.14,.16,.075])
    grid.auto_set_font_size(False);grid.set_fontsize(8);grid.scale(1,1.85)
    for (i,j), cell in grid.get_celld().items():
        cell.set_edgecolor("#CFD7E2")
        cell.set_facecolor("#EAF2F9" if i==0 else "#FFFFFF" if i%2 else "#F6F8FA")
    bx=fig.add_axes([.59,.25,.37,.54])
    bx.set_xlim(0,6); bx.set_ylim(4,0); bx.set_xticks(np.arange(6)+.5)
    cols=[(s,m) for s in SIGS for m in METHODS]
    bx.set_xticklabels([NAME[s][:4]+"\n"+("UC" if m=="ucell_signed" else "BC") for s,m in cols],fontsize=8)
    bx.set_yticks(np.arange(4)+.5);bx.set_yticklabels([tag(q) for q in donors])
    for i,did in enumerate(donors):
        for j,(sid,method) in enumerate(cols):
            a=d[d.donor_id.eq(did)&d.signature_id.eq(sid)&d.method.eq(method)].iloc[0]
            color="#C0DDCE" if a.effect_status=="ESTIMABLE" else "#E6E8EF" if a.first_failed_step=="finite_scores_lt400" else "#F6E2C4"
            bx.add_patch(PatchFace((j,i),color))
            tail=f'{int(a.n_support_S)}/{int(a.n_support_R)}' if a.groupable else '—'
            bx.text(j+.5,i+.53,f'{a.n_finite}\n{tail}',ha="center",va="center",fontsize=8,color="#1D3440")
    for z in bx.spines.values(): z.set_visible(False)
    bx.tick_params(length=0)
    fig.text(.055,.92,"Where comparison stops in the new GBM study",fontsize=18,weight="bold",color="#152737")
    fig.text(.055,.86,"GSE185214 · registered donors, group formation and depth-adjusted cycle effects",fontsize=10,color="#374151")
    fig.text(.585,.816,"Each tile: finite scores / depth-supported S:R",fontsize=9,weight="semibold")
    fig.legend(handles=[Patch(facecolor=x,label=y) for x,y in [
              ("#C0DDCE","M1 estimable"),("#E6E8EF","Too few finite scores"),("#F6E2C4","Tail lost at depth overlap")]],
              loc="lower left",bbox_to_anchor=(.57,.09),ncol=3,frameon=False,fontsize=7.2)
    fig.text(.055,.09,"Donors remain separate. The ≥100-per-tail rule is applied to each comparison.",fontsize=8.8)
    save(fig,"FigS1_new_GBM_comparability")

def PatchFace(x,color):
    from matplotlib.patches import Rectangle
    return Rectangle(x,1,1,facecolor=color,edgecolor="white",linewidth=1.3)

def exceptions():
    d=table("five_fu_donor_pairs.csv")
    v=table("hcmi_cycle_and_colow_versions.csv")
    fig, ax=plt.subplots(1,2,figsize=(11.7,5.5),layout="constrained")
    a,b=ax
    for i,ds in enumerate([PDAC,"GSE173278"]):
        q=d[d.dataset_id.eq(ds)]
        for j,m in enumerate(METHODS):
            x=q[m+"_effect_own_units"].dropna().to_numpy()
            y=i*3+j*.75+np.linspace(-.23,.23,len(x))
            a.scatter(x,y,facecolors="none",edgecolors=C[m],marker=MARK[m],s=24)
            a.scatter(np.mean(x),i*3+j*.75,c=C[m],marker=MARK[m],s=75,zorder=4)
    a.axvline(0,c="#6B7280",ls="--",lw=.8)
    a.set_yticks([.375,3.375],["Krieger\n12/12","GSE173278\n7/10"])
    a.invert_yaxis()
    a.set_title("A · 5-FU differs between studies",loc="left",fontweight="bold")
    a.set_xlabel("Unadjusted cycle S−R (mean log1p(CP10k))")
    a.legend(handles=method_legend(),loc="best",frameon=False)
    z=v[v.method.eq("ucell_signed")]
    for i,(did,q) in enumerate(z.groupby("donor_id",sort=True)):
        q=q.set_index("comparison_version")
        c,r=q.loc[["complete","reduced"],"r3_cycle_M1"]
        b.plot([c,r],[i,i],color="#7C8792",lw=1,zorder=1)
        b.scatter(c,i,color="#0072B2",marker="o",s=40,zorder=3)
        b.scatter(r,i,color="#D55E00",marker="x",s=50,zorder=4)
    b.set_yticks(range(4),[tag(x) for x in sorted(z.donor_id.unique())])
    b.axvline(0,color="#7C8792",ls="--",lw=.8)
    b.invert_yaxis()
    b.set_xlabel("Oxaliplatin UCell cycle M1 S−R")
    b.set_title("B · One near-zero direction changes",loc="left",fontweight="bold")
    b.legend(handles=[
        Line2D([],[],marker="o",color="#0072B2",ls="",label="312 genes"),
        Line2D([],[],marker="x",color="#D55E00",ls="",label="164 genes; signature inputs removed")],
        loc="lower right",frameon=False,fontsize=8)
    fig.suptitle("Study differences and sensitivity of the cycle direction",fontsize=15,weight="bold")
    save(fig,"FigS2_5FU_study_difference_and_0073")

def states():
    d=table("known_state_composition_and_events.csv")
    v=table("known_state_paired_descriptives.csv")
    d=d[d.dataset_id.eq(HCMI)]
    v=v[v.author_state.eq("GLS")]
    slots=[(k,m) for k in sorted(d.donor_id.unique()) for m in METHODS]
    palette={"GLS":"#3B79A3","MOS":"#D89A42","PLS":"#559378","Unknown":"#A989B4",
             "Unmatched":"#CDD4DD","Unexpected_author_code":"#778096"}
    fig=plt.figure(figsize=(12.9,8.0))
    ax=fig.add_axes([.14,.17,.39,.68])
    bx=fig.add_axes([.62,.17,.21,.68])
    labels=[]
    for i,(k,m) in enumerate(slots):
        for arm,dy in [("S",-.17),("R",.17)]:
            a=d[d.donor_id.eq(k)&d.method.eq(m)&d.arm.eq(arm)].set_index("author_state")
            left=0
            for state,col in palette.items():
                f=a.loc[state,"state_fraction_of_all_arm"]
                ax.barh(i+dy,f,left=left,height=.27,color=col,edgecolor="white",lw=.25)
                left+=f
            ax.text(-.034,i+dy,arm,va="center",ha="right",fontsize=8,color=C[arm])
        q=v[v.donor_id.eq(k)&v.method.eq(m)].iloc[0]
        labels.append(tag(k)+" · "+("UC" if m=="ucell_signed" else "BC"))
        e=q.within_matched_depth_cycle_pp
        bx.scatter(e,i,color=C[m],marker=MARK[m],s=35)
        count=f"{int(q.overlap_events_S)}/{int(q.overlap_n_S)} vs {int(q.overlap_events_R)}/{int(q.overlap_n_R)}"
        bx.text(1.05,i,count,transform=bx.get_yaxis_transform(),va="center",ha="left",fontsize=8)
    for zz in [ax,bx]:
        zz.set_ylim(len(slots)-.45,-.56)
        zz.set_yticks(range(len(slots)))
        zz.tick_params(axis="y",length=0)
    ax.set_yticklabels(labels)
    bx.set_yticklabels(labels,fontsize=8)
    ax.set_xlim(0,1)
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xlabel("Share of original support in each group")
    bx.set_xlabel("S−R in GLS (percentage points)")
    bx.set_xlim(-1.1,10.3)
    bx.axvline(0,c="#718096",ls="--",lw=.8)
    fig.text(.05,.955,"Author state coverage and within-GLS co-low proportions",fontsize=16,weight="bold",color="#152737")
    fig.text(.05,.914,"GSE297148 · author-assigned putative malignant nuclei. PLS is stored as ALS in the released tables.",fontsize=9.5)
    fig.text(.14,.862,"A · S/R state composition",fontsize=10,weight="bold")
    fig.text(.62,.862,"B · Depth/cycle-overlap GLS",fontsize=10,weight="bold")
    fig.text(.855,.862,"Events / cells in S vs R",fontsize=8,weight="bold")
    fig.legend(handles=[Patch(facecolor=col,label=s) for s,col in palette.items() if s!="Unexpected_author_code"],loc="lower left",
               bbox_to_anchor=(.045,.071),frameon=False,ncol=5,fontsize=8)
    fig.text(.05,.043,"GLS is the only named state with sufficient overlap. Multi-state standardization was not estimable.",fontsize=8.7)
    save(fig,"FigS3_HCMI_state_composition_and_GLS")

def independent():
    d=table("independent_cycle_effects.csv")
    fig, axes=plt.subplots(1,3,figsize=(11.7,4.0),layout="constrained",sharex=True)
    for ax,s in zip(axes,SIGS):
        q=d[d.signature_id.eq(s)]
        for i,(k,z) in enumerate(q.groupby("donor_id")):
            for j,m in enumerate(METHODS):
                w=z[z.method.eq(m)].set_index("version")
                vals=w.loc[[VERSION,REDUCED],"effect"].to_numpy()
                y=i+(j-.5)*.18
                ax.plot(vals,[y,y],lw=1,color=C[m],alpha=.6)
                for off,v in enumerate(vals):
                    ax.scatter(v,y,edgecolor=C[m],facecolor=C[m] if off==0 else "white",s=38,marker=MARK[m],zorder=3)
        ax.set_title(NAME[s],loc="left",fontweight="bold")
        ax.set_yticks(range(3),[tag(k) for k in sorted(q.donor_id.unique())])
        ax.set_ylim(2.3,-.3)
        ax.axvline(0,c="#6B7280",ls="--",lw=.7)
        ax.set(xlabel="Cycle M1 S−R")
    axes[-1].legend(handles=method_legend(),loc="lower left",frameon=False,fontsize=8)
    fig.suptitle("Independent pancreatic PDOs · GSE214295\nFilled: fixed full cycle. Open: all 11 signature inputs removed.",fontsize=13,weight="bold")
    save(fig,"FigS4_GSE214295_independent_cycle")

def controls():
    d=table("matched_reference_draw_comparisons.csv")
    s=table("matched_reference_summary.csv")
    fig,ax=plt.subplots(2,2,figsize=(11.1,6.6),layout="constrained",sharex=True)
    for i,ds in enumerate([PDAC,HCMI]):
        for j,m in enumerate(METHODS):
            x=ax[i,j]
            z=d[d.dataset_id.eq(ds)&d.method.eq(m)&d.eligible_reference]
            v=z.reference_minus_real_pp
            lo=float(d.reference_minus_real_pp.min())
            hi=float(d.reference_minus_real_pp.max())
            edges=np.linspace(np.floor(lo)-.5,max(np.ceil(hi),0)+.5,32)
            x.hist(v,bins=edges,color=C[m],alpha=.77,edgecolor="white",lw=.55)
            x.axvline(0,ls="--",c="#232F3E",lw=1)
            sr=s[s.dataset_id.eq(ds)&s.method.eq(m)].iloc[0]
            x.set_title(STUDIES[ds]+" · "+NAMES[m],loc="left",fontweight="semibold",fontsize=9.4)
            x.text(.975,.92,f"{int(sr.n_reaches)}/{int(sr.n_eligible_draws)} reach the real gap",transform=x.transAxes,
                   ha="right",va="top",fontsize=8,color="#1F2937")
            x.set(ylabel="Reference draws")
            if i==1: x.set_xlabel("Reference gap − corresponding real gap (percentage points)")
    fig.suptitle("Cycle/feature-matched random signatures as a reference",fontsize=15,weight="bold")
    save(fig,"FigS5_oxaliplatin_matched_reference")

r3()
if a.only=="all":
    explain_gbm()
    exceptions()
    states()
    independent()
    if (DATA/"matched_reference_draw_comparisons.csv").is_file():
        controls()
print("Rendered figures into",OUT)
