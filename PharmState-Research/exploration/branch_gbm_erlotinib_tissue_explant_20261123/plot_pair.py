"""Plot the eight donor-region positions. Missing comparisons stay visible."""
import os
from statistics import mean

from prepare_inputs import OUT, POSITIONS, csv_to, read_csv, read_json, save_json, sha256
from aggregate import METHODS, MATERIALS, number, HOLD

os.environ.setdefault("MPLCONFIGDIR", str(OUT/"cache/mpl"))
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

NAME = {"ucell_signed":"UCell","bcs":"Beyondcell"}
COLORS = {"tissue":"#096D7A", "explant":"#B0523B"}
MARKERS = {"tissue":"s", "explant":"o"}
VERDICTS = {
    "both_materials_both_methods_negative":"Both materials lower",
    "tissue_positive_both_methods":"Tissue higher",
    "direction_mixed":"Directions differ",
    "exact_zero_in_at_least_one_method":"Exact zero in a method",
}
STYLE = {
    "font.family":"DejaVu Sans","font.size":10.0,"axes.edgecolor":"#9AA9B1","axes.spines.top":False,
    "axes.spines.right":False,"pdf.fonttype":42,"xtick.color":"#425866","ytick.color":"#3D5664","text.color":"#203C49",
}


def plot_values(pairs, method_pairs, summary):
    fig, axes = plt.subplots(1,3,figsize=(12.5,6.65),gridspec_kw={"width_ratios":[1,1,.60]},sharey=True)
    fig.subplots_adjust(left=.135,right=.97,bottom=.213,top=.77,wspace=.27)
    axis_values = [0.,-.01,.01]
    plot_data=[]
    for i,(donor,region) in enumerate(POSITIONS):
        pair=pairs[donor,region]
        for method in METHODS:
            single=method_pairs[donor,region,method]
            for material in MATERIALS:
                prefix=f"{material}_{method}_164"
                estimate=number(pair,prefix)
                kind="common_units" if estimate is not None else "HOLD"
                units=pair[f"{material}_common_GSMs"]
                high,low=pair[prefix+"_high"],pair[prefix+"_low"]
                reason=pair[prefix+"_reason"]
                if estimate is None and pair["pair_164"]==HOLD and single["method_specific_pair"]=="True":
                    estimate=number(single,material+"_estimate")
                    units=single[material+"_GSMs"]
                    high,low=single[material+"_high"],single[material+"_low"]
                    kind="method_specific"
                if estimate is not None:
                    axis_values.append(estimate)
                plot_data.append(dict(donor=donor,region=region,row=i,method=method,material=material,
                    estimate=estimate,source_GSMs=units,support_high=high,support_low=low,
                    display_status=kind,pair_verdict=pair["pair_164"],reason=reason))
    low,high=min(axis_values),max(axis_values)
    span=max(high-low,.05)
    limits=(low-.1*span,high+.1*span)

    for j,method in enumerate(METHODS):
        ax=axes[j]
        ax.set_title(NAME[method],loc="left",fontweight="bold",fontsize=13,pad=11)
        ax.set(xlim=limits,ylim=(7.5,-.5))
        ax.axvspan(-.01,.01,color="#E9F0F3",zorder=0)
        ax.axvline(0,ls="--",lw=.9,color="#718895",zorder=1)
        for y in (1.5,3.5,5.5):
            ax.axhline(y,color="#DCE5E9",lw=.8,zorder=0)
        ax.grid(axis="x",color="#E5ECEF",lw=.65)
        ax.set_axisbelow(True)
        ax.set_xlabel("Depth-adjusted high minus low",fontsize=10.2,labelpad=8)
        for i,_ in enumerate(POSITIONS):
            chosen=[r for r in plot_data if r["row"]==i and r["method"]==method]
            by_kind={r["material"]:r for r in chosen}
            a,b=(by_kind[material] for material in MATERIALS)
            if a["estimate"] is not None and b["estimate"] is not None:
                ax.plot([a["estimate"],b["estimate"]],[i-.14,i+.14],color="#8397A4",lw=1.05,
                        ls="-" if a["display_status"]!="method_specific" else ":",zorder=2)
            for n,r in enumerate(chosen):
                if r["estimate"] is None:
                    continue
                kind=r["material"]
                face="white" if r["display_status"]=="method_specific" else COLORS[kind]
                ax.scatter(r["estimate"],i+(-.14 if n==0 else .14),s=54,marker=MARKERS[kind],
                           c=face,edgecolor=COLORS[kind],lw=1.25,zorder=3)
        ax.tick_params(axis="y",length=0)
    axes[0].set_yticks(range(8),[f"{d}  R{r}" for d,r in POSITIONS],fontsize=10.1)
    axes[1].tick_params(labelleft=False)
    status=axes[2]
    status.set(xlim=(0,1))
    status.axis("off")
    status.set_title("Paired direction",loc="left",fontweight="bold",fontsize=12,pad=11)
    for i,(donor,region) in enumerate(POSITIONS):
        row=pairs[donor,region]
        mark=row["pair_164"]
        one_method=mark==HOLD and any(row[f"{m}_alone_pair_164"]=="True" for m in METHODS)
        hold_label="Tissue HOLD" if not row["tissue_common_GSMs"] and row["explant_common_GSMs"] else "HOLD"
        label=VERDICTS.get(mark,"One method only" if one_method else hold_label)
        color="#154F54" if mark=="both_materials_both_methods_negative" else "#984733" if mark!="HOLD" else "#617682"
        status.text(0,i,label,ha="left",va="center",fontsize=9.5,color=color)
        if i in (1,3,5):
            status.axhline(i+.5,color="#DCE5E9",lw=.8)
    fig.text(.135,.941,"Erlotinib signature and cycle RNA in matched GBM tissue and explants",fontsize=16.3,weight="bold")
    fig.text(.135,.887,f"GSE173278  |  164-gene cycle score  |  {summary['common_eligible_positions']} of 8 common-evaluable positions",
             color="#405B68",fontsize=11)
    handles=[Line2D([0],[0],marker=MARKERS[m],color="none",markerfacecolor=COLORS[m],markeredgecolor=COLORS[m],
                    label=title,markersize=6) for m,title in (("tissue","Original tissue"),("explant","First-generation explant"))]
    if summary["method_specific_only_positions"]:
        handles.append(Line2D([0],[0],marker="s",color="none",markerfacecolor="white",markeredgecolor=COLORS["tissue"],
                              label="One scoring method only",markersize=6))
    fig.legend(handles=handles,loc="lower left",bbox_to_anchor=(.130,.075),frameon=False,ncol=len(handles),fontsize=9.4)
    fig.text(.135,.046,"Markers use each material’s own depth support. Shading marks |difference| < 0.01. Region labels are donor-specific.",
             color="#435F6C",fontsize=9.2)
    return fig,plot_data


def plot_eligibility(pairs, summary):
    fig, axes=plt.subplots(1,2,figsize=(12,6.5),sharey=True)
    fig.subplots_adjust(left=.14,right=.96,bottom=.13,top=.78,wspace=.2)
    eligibility=read_csv(OUT/"tables/02_sample_method_eligibility.csv")
    plotted=[]
    for ax,method in zip(axes,METHODS):
        ax.set(xlim=(0,1),ylim=(7.5,-.5))
        ax.set_title(NAME[method],loc="left",fontsize=13,weight="bold")
        ax.tick_params(axis="x",bottom=False,labelbottom=False)
        for i,(donor,region) in enumerate(POSITIONS):
            row=next(r for r in eligibility if r["donor"]==donor and int(r["region"])==region and
                     r["material"]=="tissue" and r["analysis_role"] in ("primary_candidate","primary_representative") and
                     r["method"]==method and r["version"]=="164")
            plot=dict(donor=donor,region=region,method=method,gsm=row["gsm"],n_finite=row["n_finite"],
                      support_high=row["support_high"],support_low=row["support_low"],stage=row["earliest_failed_stage"])
            plotted.append(plot)
            ax.text(.03,i,f'{row["gsm"]}   finite {row["n_finite"]}   retained {row["support_high"]}/{row["support_low"]}',va="center",fontsize=8.7)
            ax.text(.66,i,row["earliest_failed_stage"].replace("_"," "),va="center",fontsize=8.4,color="#984733")
    axes[0].set_yticks(range(8),[f"{d}  R{r}" for d,r in POSITIONS])
    fig.text(.14,.94,"Eligibility of matched GBM tissue and explant positions",fontsize=17,weight="bold")
    fig.text(.14,.89,f"GSE173278  |  {summary['common_eligible_positions']} of 8 positions assessable by both scoring methods",fontsize=11)
    fig.text(.14,.055,"Rows retain all planned locations. Counts at the last checked stage are shown.",fontsize=9.5)
    return fig,plotted


def trace(pairs):
    units=read_csv(OUT/"tables/03_unit_effects.csv")
    good=[row for row in pairs.values() if row["pair_164"]!=HOLD]
    if good:
        slot=good[0]
        matches=[]
        for material in MATERIALS:
            gsms=slot[f"{material}_common_GSMs"].split("|")
            rr=[r for r in units if r["gsm"] in gsms and r["method"]=="ucell_signed" and r["version"]=="164"]
            assert len(rr)==len(gsms) and all(r["status"]=="eligible_support" for r in rr)
            shown=float(slot[f"{material}_ucell_signed_164"])
            assert abs(mean(float(r["estimate"]) for r in rr)-shown)<1e-12
            assert sum(int(r["support_high"]) for r in rr)==int(slot[f"{material}_ucell_signed_164_high"])
            assert sum(int(r["support_low"]) for r in rr)==int(slot[f"{material}_ucell_signed_164_low"])
            for r in rr:
                matches.append(dict(donor=r["donor"],region=r["region"],method=r["method"],version=r["version"],
                                    material=material,gsm=r["gsm"],support_high=r["support_high"],support_low=r["support_low"],
                                    unit_effect=r["estimate"],plotted_region_mean=shown,check="MATCH"))
    else:
        r=next(r for r in units if r["gsm"]=="GSM5264759" and r["method"]=="ucell_signed" and r["version"]=="164")
        assert int(r["n_finite"])<400 and r["status"]=="HOLD"
        matches=[dict(donor=r["donor"],region=r["region"],method=r["method"],version=r["version"],material=r["material"],
                      gsm=r["gsm"],n_finite=r["n_finite"],support_high=r["support_high"],support_low=r["support_low"],
                      earliest_failed_stage=r["earliest_failed_stage"],check="MATCH_HOLD")]
    csv_to(OUT/"tables/07_figure_point_replay.csv",matches)
    return matches


def main():
    summary=read_json(OUT/"checks/summaries.json")
    pairs={(r["donor"],int(r["region"])):r for r in read_csv(OUT/"tables/05_paired_regions.csv")}
    single={(r["donor"],int(r["region"]),r["method"]):r for r in read_csv(OUT/"tables/05_method_specific_pairs.csv")}
    with matplotlib.rc_context(STYLE):
        fig,plotted=plot_values(pairs,single,summary) if summary["common_eligible_positions"] else plot_eligibility(pairs,summary)
        csv_to(OUT/"tables/07_figure_data.csv",plotted)
        base=OUT/"figures/gbm_tissue_explant_cycle_pair"
        for suffix in (".pdf",".png"):
            fig.savefig(base.with_suffix(suffix),dpi=300,facecolor="white")
        plt.close(fig)
    checked=trace(pairs)
    paths=[base.with_suffix(".pdf"),base.with_suffix(".png"),OUT/"tables/07_figure_data.csv",OUT/"tables/07_figure_point_replay.csv"]
    save_json(OUT/"checks/figure_replay.json",{"status":"PLOT_AND_TRACE_RECONCILED","one_position":checked,
                       "matplotlib":matplotlib.__version__,"SHA256":{str(path.relative_to(OUT)):sha256(path) for path in paths}})
    print("FIGURE_READY",summary["common_eligible_positions"],"locations",flush=True)


if __name__=="__main__":
    main()
