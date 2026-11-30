"""Reviewer figures from the archived cycle evidence and this addendum's source tables."""
from common import *

sys.path.insert(0,str(PRIOR/"inputs/plot_dependencies"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

FIG = TASK/"figures"
COL = {"ucell_signed":"#155781","bcs":"#a64719"}
METHOD_TITLE = {"ucell_signed":"UCell signed","bcs":"Beyondcell"}
METHOD_MARK = {"ucell_signed":"o","bcs":"^"}
STUDY_TITLE = {PDAC:"Krieger PDAC PDO",GBM:"GBM173 PDE",HCMI:"HCMI PAAD nuclei",
               "GSE185214":"GBM185 GBO","GSE214295":"GSE214295 mixed PDO",
               "GSE296813":"GSE296813 PDO Ctrl"}
SIGNED_STUDIES = (PDAC,GBM,HCMI,"GSE185214","GSE214295")
SIGNATURES = {"sig-21304":"Erlotinib","sig-20898":"Irinotecan","sig-21426":"Oxaliplatin"}
INK = "#1b2c38"
GRID = "#dbe4e9"
LABEL = "#344a57"
RECORDS = []


def id_short(id):
    label = id.rsplit("::",1)[-1]
    return label.split("-")[2] if label.startswith("HCM-") else label


def clean(ax,axis="x"):
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#8d9ba4")
    ax.set_axisbelow(True)
    ax.grid(axis=axis,color=GRID,linewidth=.65)
    ax.tick_params(length=3,color="#81909b")


def letter(ax,l):
    ax.text(-.025,1.045,l,transform=ax.transAxes,ha="right",va="bottom",fontweight="bold",color=INK)


def save(fig,name,sources):
    FIG.mkdir(exist_ok=True)
    dpi = 300
    paths = [FIG/(name+".pdf"),FIG/(name+".png")]
    fig.savefig(paths[0],metadata={"Title":name,"CreationDate":None,"ModDate":None})
    fig.savefig(paths[1],dpi=dpi,facecolor="white")
    RECORDS.append({"figure":name,"width_in":fig.get_figwidth(),"height_in":fig.get_figheight(),
                    "png_dpi":dpi,"outputs":[{"path":task_rel(p),"sha256":sha(p)} for p in paths],
                    "sources":[{"path":loc(p),"sha256":sha(p)} for p in sources]})
    plt.close(fig)


def figure1():
    cols = ["dataset_id","donor_id","signature_id","version","effect_definition",
            "ucell_signed_effect_own_units","bcs_effect_own_units",
            "ucell_signed_hold_reasons","bcs_hold_reasons","n_units_planned",
            "S_Jaccard_equal_unit","R_Jaccard_equal_unit","n_units_with_both_effects"]
    p1,p2 = [PRIOR/"tables"/(f+".csv") for f in ("r3_donor_pairs","independent_donor_pairs")]
    prior = pd.concat([read(p,usecols=cols).assign(archive_table=loc(p)) for p in (p1,p2)])
    source = prior[prior.dataset_id.isin(SIGNED_STUDIES) & prior.signature_id.isin(SIGNATURES) &
                  prior.version.eq(VERSIONS[0])].sort_values(["dataset_id","signature_id","donor_id"])
    assert not source.duplicated(["dataset_id","signature_id","donor_id"]).any()
    assert source.effect_definition.eq("M1 depth-adjusted").all()
    dest = TABLE/"figure1_cycle_membership_source.csv"
    write(dest,source)
    fig, axs = plt.subplots(2,3,figsize=(10.5,6.5),layout="constrained",
                           gridspec_kw={"height_ratios":[1.12,1]})
    vals = source[[m+"_effect_own_units" for m in METHODS]].to_numpy()
    lim = 1.08*max(abs(np.nanmin(vals)),abs(np.nanmax(vals)))
    for j,(sig,drug) in enumerate(SIGNATURES.items()):
        a,b = axs[:,j]
        subset = source[source.signature_id.eq(sig)]
        for ax in (a,b):
            ax.set_ylim(len(SIGNED_STUDIES)-.45,-.55)
            ax.set_yticks(range(len(SIGNED_STUDIES)),[STUDY_TITLE[s] if j==0 else "" for s in SIGNED_STUDIES])
            clean(ax)
            ax.yaxis.grid(color=GRID,linewidth=.6)
        a.axvline(0,color=INK,linewidth=.7)
        a.set_xlim(-lim,lim)
        a.set_title(drug,loc="left",fontweight="bold")
        a.set_xlabel("Cycle S−R · mean log1p(CP10k)")
        b.set_xlim(-.04,1.04)
        b.set_xticks([0,.25,.50,.75,1])
        b.set_xlabel("Cell membership Jaccard")
        for i,study in enumerate(SIGNED_STUDIES):
            d = subset[subset.dataset_id.eq(study)].sort_values("donor_id")
            for m,dodge in zip(METHODS,(-.16,.13)):
                y = np.linspace(-.042,.042,len(d)) + i+dodge
                f = d[m+"_effect_own_units"]
                a.scatter(f,y,s=20,color=COL[m],marker=METHOD_MARK[m],edgecolors="white",
                          linewidths=.35,zorder=3,alpha=.92)
                a.text(.99,i+dodge,f"{f.notna().sum()}/{len(d)}",transform=a.get_yaxis_transform(),
                       ha="right",va="center",color=COL[m],fontsize=7)
            for arm,dodge,mark,col in (("S",-.14,"o","#344c62"),("R",.15,"s","#828b58")):
                f = d[arm+"_Jaccard_equal_unit"]
                b.scatter(f,np.linspace(-.042,.042,len(d)) + i+dodge,s=22,marker=mark,
                          facecolors="none",edgecolors=col,linewidths=.8,zorder=3)
        letter(a,chr(ord("A")+j))
        letter(b,chr(ord("D")+j))
    handles = [Line2D([],[],marker=METHOD_MARK[m],linestyle="none",color=COL[m],
                      label=METHOD_TITLE[m]) for m in METHODS]
    handles += [Line2D([],[],marker=s,linestyle="none",markerfacecolor="white",markeredgecolor=c,
                       color=c,label=label) for s,c,label in (("o","#344c62","S membership"),
                                                              ("s","#828b58","R membership"))]
    fig.legend(handles=handles,loc="outside lower center",ncols=4,frameon=False)
    save(fig,"Fig1_cycle_and_membership",(dest,p1,p2))


def five_fu():
    p = TABLE/"five_fu_plot_source.csv"
    all_rows = read(p)
    for version,file_key in ((VERSIONS[0],"full"),(VERSIONS[1],"remove_all11")):
        df = all_rows[all_rows.version.eq(version) &
                      all_rows.estimand_roster.eq("same_units_both_three_steps")]
        fig,axes = plt.subplots(2,2,figsize=(8.2,6.2),layout="constrained",sharey=True)
        lim = max(.10,float(df.effect.abs().max())*1.13)
        order = ["M0_full","M0_on_M1","M1"]
        for i,study in enumerate((PDAC,GBM)):
            for j,m in enumerate(METHODS):
                ax = axes[i,j]
                x = df[df.dataset_id.eq(study)&df.method.eq(m)].pivot(
                        index="donor_id",columns="step",values="effect")[order]
                count = x.notna().all(axis=1).sum()
                ax.axhspan(-.01,.01,color="#edf3f7",zorder=0)
                ax.axhline(0,color=INK,linewidth=.85)
                for values in x.dropna().to_numpy():
                    ax.plot(range(3),values,color=COL[m],alpha=.36,marker="o",
                            markersize=3.3,linewidth=.85,zorder=2)
                avg = x.mean()
                ax.plot(range(3),avg,color=COL[m],marker="D",markersize=5.5,linewidth=2.1,zorder=3)
                ax.set_ylim(-lim,lim)
                ax.set_xlim(-.25,2.25)
                ax.set_xticks([0,1,2],["All eligible\nM0","Depth overlap\nM0","Same cells\nM1"])
                ax.set_title(f"{STUDY_TITLE[study]} · {METHOD_TITLE[m]}",loc="left",fontweight="bold")
                ax.text(.98,.94,f"{count}/{len(x)} shared donors",transform=ax.transAxes,
                        ha="right",va="top",fontsize=8,color=LABEL)
                ax.text(.98,.86,f"Shared M1 mean {avg.iloc[2]:+.3f}",transform=ax.transAxes,
                        ha="right",va="top",fontsize=8,color=COL[m])
                if j==0:
                    ax.set_ylabel("Cycle S−R · mean log1p(CP10k)")
                clean(ax,"y")
                letter(ax,chr(ord("A")+i*2+j))
        fig.legend(handles=[Line2D([],[],marker="o",color="#6b8b9a",label="Donor"),
                            Line2D([],[],marker="D",color=INK,label="Donor mean"),
                            Patch(facecolor="#edf3f7",label="|S−R| < 0.01")],
                   loc="outside lower center",ncols=3,frameon=False)
        save(fig,"FigS_5FU_depth_"+file_key,(p,TABLE/"five_fu_units.csv"))


def figure2():
    source = TABLE/"colow_baseline.csv"
    d = read(source)
    d = d[d.version.eq(FULL)].copy()
    p = TABLE/"figure2_actual_rates_source.csv"
    write(p,d)
    fig,axs = plt.subplots(2,2,figsize=(8.4,7.2),layout="constrained",sharex=True,
                           gridspec_kw={"height_ratios":[2.25,1]})
    max_rate = 100*d[["S_fraction","R_fraction"]].max().max()
    for i,ds in enumerate((PDAC,HCMI)):
        for j, m in enumerate(METHODS):
            x = d[d.dataset_id.eq(ds)&d.method.eq(m)].sort_values("donor_id").reset_index(drop=True)
            ax = axs[i,j]
            for y,v in x.iterrows():
                if v.status=="ESTIMABLE_ACTUAL":
                    s,r = 100*v.S_fraction,100*v.R_fraction
                    ax.plot([r,s],[y,y],color="#83939c",linewidth=.9,zorder=2)
                    ax.scatter(s,y,marker="o",s=32,color="#173f59",edgecolors="white",linewidths=.4,zorder=3)
                    ax.scatter(r,y,marker="^",s=38,color="#a64719",edgecolors="white",linewidths=.4,zorder=3)
                    if v.model_status!="eligible":
                        ax.text(.98,y,"H0",transform=ax.get_yaxis_transform(),ha="right",va="center",
                                fontsize=7,color=LABEL)
                else:
                    ax.text(.98,y,"HS",transform=ax.get_yaxis_transform(),ha="right",va="center",
                            fontsize=8,color=LABEL)
            ax.set_ylim(len(x)-.48,-.52)
            ax.set_yticks(range(len(x)),[id_short(v) for v in x.donor_id] if j==0 else [""]*len(x))
            ax.set_xlim(-.6,max_rate*1.13)
            ax.set_title(f"{STUDY_TITLE[ds]} · {METHOD_TITLE[m]}",loc="left",fontweight="bold")
            if i==1:
                ax.set_xlabel("Observed co-low (%)")
            clean(ax)
            letter(ax,chr(ord("A")+2*i+j))
    fig.legend(handles=[Line2D([],[],marker="o",linestyle="none",color="#173f59",label="Predicted S"),
                        Line2D([],[],marker="^",linestyle="none",color="#a64719",label="Predicted R"),
                        Line2D([],[],linestyle="none",label="H0  model HOLD"),
                        Line2D([],[],linestyle="none",label="HS  support HOLD")],
               loc="outside lower center",ncols=4,frameon=False)
    save(fig,"Fig2_oxaliplatin_159_actual",(p,source))


def colow_sensitivity():
    p, p2 = TABLE/"colow_version_pairs.csv", TABLE/"colow_donors.csv"
    pairs = read(p)
    all_df = read(p2)
    external = all_df[all_df.dataset_id.isin(["GSE214295","GSE296813"]) & all_df.version.eq(SENS)]
    fig,axs = plt.subplots(2,2,figsize=(9.1,8.35),layout="constrained",
                           gridspec_kw={"height_ratios":[2.1,1]})
    pair_min = min(-2,pairs[["old_difference_pp","new_difference_pp"]].min().min()-1)
    pair_max = pairs[["old_difference_pp","new_difference_pp"]].max().max()+2
    xmin = min(-3,external.difference_pp.min()-3)
    xmax = max(10,external.difference_pp.max()+4)
    for j, m in enumerate(METHODS):
        a,b = axs[:,j]
        x = pairs[pairs.method.eq(m)].sort_values(["dataset_id","donor_id"],ascending=[False,True]).reset_index(drop=True)
        labels = [("K " if r.dataset_id==PDAC else "H ")+id_short(r.donor_id) for r in x.itertuples()]
        for i,r in x.iterrows():
            if r.status=="ESTIMABLE_PAIRED":
                s,t = r.old_difference_pp,r.new_difference_pp
                a.plot([s,t],[i,i],color="#809298",linewidth=1.1,zorder=2)
                a.scatter(s,i,marker="s",s=35,facecolors="white",edgecolors="#3e5666",linewidths=1.0,zorder=3)
                a.scatter(t,i,s=24,color=COL[m],edgecolors="white",linewidths=.5,zorder=4)
            else:
                a.text(.98,i,"HOLD",transform=a.get_yaxis_transform(),ha="right",va="center",
                       color=LABEL,fontsize=8)
        a.set_xlim(pair_min,pair_max)
        a.set_yticks(range(len(x)),labels if j==0 else [""]*len(x))
        a.set_ylim(len(x)-.45,-.55)
        a.set_title(f"Same cells · {METHOD_TITLE[m]}",loc="left",fontweight="bold")
        a.set_xlabel("Co-low S−R (percentage points)")
        x = external[external.method.eq(m)].sort_values(["dataset_id","donor_id"]).reset_index(drop=True)
        for i,r in x.iterrows():
            if r.status=="ESTIMABLE_ACTUAL":
                b.scatter(r.difference_pp,i,s=39,color=COL[m],marker=METHOD_MARK[m],edgecolors="white",
                          linewidths=.5,zorder=3)
            else:
                b.text(.98,i,"HOLD",transform=b.get_yaxis_transform(),ha="right",va="center",
                       color=LABEL,fontsize=8)
        label = ["GSE"+r.dataset_id[3:]+" · "+id_short(r.donor_id) for r in x.itertuples()]
        b.set_yticks(range(len(x)),label if j==0 else [""]*len(x))
        b.set_ylim(len(x)-.45,-.55)
        b.set_xlim(xmin,xmax)
        b.set_title(f"158 genes · {METHOD_TITLE[m]}",loc="left",fontweight="bold")
        b.set_xlabel("Co-low S−R (percentage points)")
        for ax,offset in ((a,0),(b,2)):
            ax.axvline(0,color=INK,linewidth=.75)
            clean(ax)
            letter(ax,chr(ord("A")+offset+j))
    fig.legend(handles=[Line2D([],[],marker="s",markerfacecolor="white",markeredgecolor="#3e5666",
                              linestyle="none",label="159 genes"),
                        Line2D([],[],marker="o",linestyle="none",color=INK,label="158 genes"),
                        Line2D([],[],linestyle="none",label="K  Krieger PDO   H  HCMI nuclei")],
               loc="outside lower center",ncols=3,frameon=False)
    save(fig,"FigS_oxaliplatin_remove_GPX1",(p,p2))


def hcmi():
    p = TABLE/"hcmi_fig2_donors.csv"
    d = read(p)
    fig,axs = plt.subplots(1,2,figsize=(9,4),layout="constrained",sharex=True)
    cats = [("named_pp","Named","#20657c",None),("author_unclassified_pp","Unclassified","#bf6c2e","///"),
            ("unmatched_pp","Unmatched","#65747e","xx")]
    xlim = max(1,d.original_difference_pp.max()*1.12)
    for j,m in enumerate(METHODS):
        a = d[d.method.eq(m)].sort_values("donor_id").reset_index(drop=True)
        ax = axs[j]
        positive = np.zeros(len(a))
        negative = np.zeros(len(a))
        for column,_,color,hatch in cats:
            val = a[column].to_numpy()
            start = np.where(val>=0, positive, negative)
            ax.barh(a.index,val,left=start,color=color,hatch=hatch,edgecolor="#fcfcfc",
                    linewidth=.35,height=.47)
            positive += np.maximum(0,val)
            negative += np.minimum(0,val)
        ax.scatter(a.original_difference_pp,a.index,color=INK,marker="D",s=34,
                   edgecolors="white",linewidths=.7,zorder=3)
        labels = [f"{id_short(r.donor_id)} · {r.coverage_fraction_S:.1%} / {r.coverage_fraction_R:.1%}"
                  for r in a.itertuples()]
        ax.set_yticks(range(len(a)),labels)
        ax.set_ylim(len(a)-.46,-.55)
        ax.set_xlim(min(-.12,float(negative.min())*1.2),max(xlim,float(positive.max())*1.1))
        ax.set_title(METHOD_TITLE[m],loc="left",fontweight="bold")
        ax.set_xlabel("Contribution to S−R (percentage points)")
        ax.axvline(0,color=INK,linewidth=.7)
        clean(ax)
        letter(ax,chr(ord("A")+j))
    patches = [Patch(facecolor=c,edgecolor="white",hatch=h,label=l) for _,l,c,h in cats]
    patches.append(Line2D([],[],marker="D",color=INK,linestyle="none",label="Total observed"))
    fig.legend(handles=patches,loc="outside lower center",ncols=4,frameon=False)
    save(fig,"FigS_HCMI_event_contributions",(p,TABLE/"hcmi_fig2_contributions.csv"))


def main():
    validate_freeze()
    log_event("figures","start","Prepare data-bound figures with explicit denominators and HOLDs",
              ("scientific-visualization",))
    with plt.rc_context({"font.family":"DejaVu Sans","font.size":9.5,"axes.labelsize":8.5,
                         "axes.titlesize":10.3,"axes.labelcolor":INK,"text.color":INK,
                         "xtick.color":LABEL,"ytick.color":LABEL,"legend.fontsize":8.4,
                         "pdf.fonttype":42,"figure.facecolor":"white"}):
        figure1()
        five_fu()
        figure2()
        colow_sensitivity()
        hcmi()
    jwrite(CHECK/"figure_manifest.json",{"time_beijing":now(),"matplotlib":matplotlib.__version__,
                                        "figures":RECORDS,"scope":"author review PDF/PNG"})
    print("FIGURES",len(RECORDS),flush=True)


if __name__=="__main__":
    main()
