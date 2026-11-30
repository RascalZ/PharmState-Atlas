"""Draw one four-donor paired figure per method and write equal-donor summaries."""
from run import BRANCH, PROTOCOL, TABLES, jread, read, write
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import pandas as pd


PRIMARY = "DMSO_reference"
COMMON = "DMSO_reference_common_range"
METHODS = {"ucell_signed": "UCell", "bcs": "Beyondcell"}
MODELS = list(jread(PROTOCOL)["roster"])
HIGH = "#007C83"
LOW = "#A13C68"
INK = "#152A38"
SECONDARY = "#435B67"
GRID = "#E0E7EB"
HOLD = "#975225"


def summary(contrasts):
    output = []
    for (method, analysis), group in contrasts.groupby(["method", "analysis"], sort=False):
        paired = group[group.status.eq("BOTH_ARMS_ESTIMABLE")]
        keep = paired[paired.cross_condition_status.eq("COMMON_RANGE_SUPPORTED")]
        for label, source in [("observed_pairs", paired), ("common_range_eligible", keep)]:
            if analysis == COMMON and label == "observed_pairs":
                continue
            output.append(dict(
                method=method, analysis=analysis, donor_set=label,
                n_donors=len(source), models="|".join(source.model),
                n_positive_both_arms=int(source.both_high_more.eq(True).sum()),
                DMSO_mean_difference_pp=source.DMSO_high_minus_low_pp.mean(),
                ICM_mean_difference_pp=source.ICM_high_minus_low_pp.mean(),
                mean_shift_pp=source.ICM_minus_DMSO_pp.mean(),
                min_shift_pp=source.ICM_minus_DMSO_pp.min(), max_shift_pp=source.ICM_minus_DMSO_pp.max(),
            ))
    write(TABLES / "equal_donor_summary.csv", output)


def limit_text(p):
    why = str(p.common_range_reason)
    if "DMSO common_range_tail_lt100" in why:
        return f"Shared range HOLD\nDMSO retained {p.DMSO_high_retained:.0f} high, {p.DMSO_low_retained:.0f} low"
    if "ICM common_range_tail_lt100" in why:
        return f"Shared range HOLD\nICM retained {p.ICM_high_retained:.0f} high, {p.ICM_low_retained:.0f} low"
    if "empty_common" in why:
        return "Shared range HOLD\nNo overlapping depth or cycle range"
    if p.status == "HOLD":
        return "Pair HOLD\nCheck the arm status and reason"
    return "Shared range HOLD\nSee the common-range reason"


def graph(method, arms, contrasts, xmax, dmin, dmax):
    primary = arms[arms.method.eq(method)].set_index(["model", "condition"], verify_integrity=True)
    paired = contrasts[contrasts.method.eq(method) & contrasts.analysis.eq(PRIMARY)].set_index("model", verify_integrity=True)
    shared = contrasts[contrasts.method.eq(method) & contrasts.analysis.eq(COMMON)].set_index("model", verify_integrity=True)
    local_style = {"font.family": "DejaVu Sans", "font.size": 10, "pdf.fonttype": 42,
                   "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                   "axes.edgecolor": "#93A1AA", "text.color": INK, "axes.labelcolor": INK,
                   "xtick.color": SECONDARY, "ytick.color": SECONDARY}
    with matplotlib.rc_context(local_style):
        fig, (a, d, t) = plt.subplots(1, 3, sharey=True, figsize=(12, 5.8),
                                      gridspec_kw={"width_ratios": [3.9, 3.1, 2.35]})
        fig.subplots_adjust(left=.147, right=.979, top=.775, bottom=.18, wspace=.20)
        fig.text(.147, .938, "Three low RNA programs by oxaliplatin signature group",
                 fontsize=15.5, fontweight="bold")
        fig.text(.147, .891, f"{METHODS[method]}  |  GSE296813  |  Four donor-derived models", color=SECONDARY, fontsize=10.5)
        fig.legend(handles=[
            Line2D([], [], ls="None", marker="o", color=HIGH, label="Signature high"),
            Line2D([], [], ls="None", marker="s", color=LOW, label="Signature low"),
            Line2D([], [], ls="None", marker="o", markerfacecolor="white", color=SECONDARY, label="DMSO"),
            Line2D([], [], ls="None", marker="D", color=INK, label="ICM"),
        ], loc="upper left", bbox_to_anchor=(.14,.872), ncol=4, frameon=False, columnspacing=1.8)
        a.set_title("Cells low in all three programs", loc="left", fontsize=11, fontweight="bold")
        d.set_title("Signature high minus low", loc="left", fontsize=11, fontweight="bold")
        t.set_title("ICM minus DMSO", loc="left", fontsize=11, fontweight="bold")
        a.set(xlim=(0,xmax), xlabel="Percent of comparable cells")
        d.set(xlim=(dmin,dmax), xlabel="Percentage points")
        a.xaxis.set_major_locator(MultipleLocator(10))
        d.xaxis.set_major_locator(MultipleLocator(10))
        for ax in (a, d):
            ax.grid(axis="x", color=GRID, lw=.65)
            ax.set_axisbelow(True)
        d.axvline(0, color="#708591", lw=.9, ls="--")
        offsets = {"DMSO": -.17, "ICM": .17}
        tick_y = [i+off for i in range(len(MODELS)) for off in offsets.values()]
        a.set(ylim=(len(MODELS)-.5, -.5), yticks=tick_y, yticklabels=list(offsets) * len(MODELS))
        a.tick_params(axis="y", length=0, pad=6, labelsize=9)
        d.tick_params(axis="y", length=0, labelleft=False)
        t.set_axis_off()
        for y, model in enumerate(MODELS):
            p = paired.loc[model]
            s = shared.loc[model]
            if y:
                for ax in (a, d, t):
                    ax.axhline(y-.5, color="#DDE6EA", lw=.75, zorder=0)
            a.text(-.153, y, model, ha="right", va="center", fontweight="bold",
                   transform=a.get_yaxis_transform(), clip_on=False)
            if p.cross_condition_status == "COMMON_RANGE_SUPPORTED":
                d.plot([p.DMSO_high_minus_low_pp,p.ICM_high_minus_low_pp], [y-.17,y+.17],
                       color="#81939D", lw=1.0, zorder=2)
            for arm, off in offsets.items():
                row = primary.loc[(model,arm)]
                pos = y+off
                if row.status != "ESTIMABLE":
                    for ax in (a, d):
                        ax.text(.03, pos, "HOLD", color=HOLD, transform=ax.get_yaxis_transform(), va="center")
                    continue
                a.plot([row.low_pct, row.high_pct], [pos+.031,pos-.031], color="#8FA1AB", lw=1)
                a.scatter(row.low_pct, pos+.031, marker="s", color=LOW, s=35, edgecolor="white", linewidth=.55, zorder=3)
                a.scatter(row.high_pct, pos-.031, marker="o", color=HIGH, s=41, edgecolor="white", linewidth=.55, zorder=3)
                if arm == "DMSO":
                    d.scatter(row.high_minus_low_pp, pos, marker="o", s=45, facecolor="white", edgecolor=SECONDARY,
                              linewidth=1.35, zorder=4)
                else:
                    d.scatter(row.high_minus_low_pp, pos, marker="D", s=47, facecolor=INK, edgecolor="white",
                              linewidth=.55, zorder=4)
            observed = f"Observed {p.ICM_minus_DMSO_pp:+.2f} pp" if pd.notna(p.ICM_minus_DMSO_pp) else "Observed shift HOLD"
            t.text(0, y-.155, observed, ha="left", va="center", fontweight="bold", fontsize=10,
                   transform=t.get_yaxis_transform())
            supported = p.cross_condition_status == "COMMON_RANGE_SUPPORTED"
            detail = f"Shared range {s.ICM_minus_DMSO_pp:+.2f} pp" if supported else limit_text(p)
            t.text(0, y+.11, detail, ha="left", va="center", fontsize=9, color=SECONDARY if supported else HOLD,
                   transform=t.get_yaxis_transform(), linespacing=1.25)
        fig.text(.147, .065, "Both arms use each model’s DMSO thresholds. Each group is ranked within its own library.",
                 fontsize=9.3, color=SECONDARY)
        fig.text(.147, .029, "Shared-range estimates retain the original groups and restrict RNA depth and 312-gene cycle scores.",
                 fontsize=9.3, color=SECONDARY)
        for ext in ["png", "pdf"]:
            fig.savefig(BRANCH / "figures" / f"pdac_icm_{method}.{ext}", dpi=300, facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    (BRANCH / "figures").mkdir(exist_ok=True)
    all_arms = read(TABLES / "model_arm_events.csv")
    all_pairs = read(TABLES / "paired_model_contrasts.csv")
    primary = all_arms[all_arms.analysis.eq(PRIMARY)]
    assert len(primary) == 16 and set(primary.model) == set(MODELS)
    xmax = max(12, primary[["high_pct", "low_pct"]].max().max()+4)
    dmin = min(-3, primary.high_minus_low_pp.min()-3)
    dmax = max(5, primary.high_minus_low_pp.max()+3)
    for name in METHODS:
        graph(name, primary, all_pairs, xmax, dmin, dmax)
    summary(all_pairs)
