"""Export the Utrecht donor figure from the archived scores, predictions and deletion table."""
import csv
import hashlib
import json
from collections import defaultdict
from math import isclose
from pathlib import Path
from statistics import mean

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent
PROJECT = OUT.parents[3]
BRANCH = PROJECT / "exploration/utrecht_irinotecan_bulk_pilot_20261124"
FILES = {
    "tables/donor_review_18.csv": "f24787f7c4221fcad3b8d07cf0fd000354f28693b4f0dd00a21936ed97103b20",
    "tables/real_line_predictions_19.csv": "a9f3f78a6f4d1f465860002918d5a08c8e40a9d67f9ebf03864f9f9b702a0a22",
    "tables/real_donor_deletions_18.csv": "3ce74a9d2ea3aa0cdcc5db19cb1e44bc8e447ce106bcf3367ba075b3756fa47b",
    "audit/real_validation.json": "d7c7193777d01931c06a8f2e185efd80d92666fe6c17cecba9ffc2631ca037d0",
}
INK, BLUE, RUST, GREY = "#1d2935", "#0d6078", "#9e481c", "#4e5c68"


def read_table(name):
    with (BRANCH / "tables" / name).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def check_close(observed, expected):
    if not isclose(float(observed), float(expected), rel_tol=0.0, abs_tol=1e-12):
        raise ValueError(f"Archived results disagree: {observed} and {expected}")


def load_results():
    for name, digest in FILES.items():
        if hashlib.sha256((BRANCH / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Input fingerprint changed: {name}")
    donors = read_table("donor_review_18.csv")
    lines = read_table("real_line_predictions_19.csv")
    deletions = {r["deleted_donor"]: r for r in read_table("real_donor_deletions_18.csv")}
    metrics = json.loads((BRANCH / "audit/real_validation.json").read_text(encoding="utf-8-sig"))
    by_donor = defaultdict(list)
    for line in lines:
        by_donor[line["donor"]].append(line)
    if len(donors) != 18 or len(lines) != 19 or len(deletions) != 18 or sum(int(r["n_repeats"]) for r in lines) != 60:
        raise ValueError("Unexpected cohort size.")
    for r in donors:
        person = r["donor"]
        for predictor in ("cycle", "cycle_signature"):
            ae = [abs(float(v["prediction_" + predictor]) - float(v["auc_median"])) for v in by_donor[person]]
            check_close(r["mae_" + predictor], mean(ae))
        check_close(r["delta"], float(r["mae_cycle"]) - float(r["mae_cycle_signature"]))
        check_close(r["delta_after_revalidation"], deletions[person]["delta_after_revalidation"])
        if int(deletions[person]["remaining_donors"]) != 17:
            raise ValueError(f"Unexpected deletion denominator: {person}")
    for key in ("mae_cycle", "mae_cycle_signature", "delta"):
        check_close(metrics[key], mean(float(r[key]) for r in donors))
    return donors, metrics


def draw(rows, summary):
    fontdir = Path("C:/Windows/Fonts")
    for name in ("msyh.ttc", "msyhbd.ttc"):
        font_manager.fontManager.addfont(str(fontdir / name))
    face = font_manager.FontProperties(fname=str(fontdir / "msyh.ttc")).get_name()
    plt.rcParams.update({"font.family": face, "font.size": 8, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": GREY, "ytick.color": INK, "axes.unicode_minus": True,
                         "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "utrecht-donor-figure-v1", "savefig.facecolor": "white"})
    fig = plt.figure(figsize=(165 / 25.4, 148 / 25.4), facecolor="white")
    def text_at(x, y, label, size=8, **style):
        return fig.text(x, y, label, va="center", fontsize=size, **style)

    text_at(.018, .969, "图 3", 12, color=BLUE, weight="bold")
    text_at(.102, .969, "乌得勒支 PDO 的伊立替康留出预测误差", 13.0, weight="bold")
    text_at(.018, .926, "结直肠肿瘤 PDO · 18 位供者、19 株、60 条母药单药记录 · 给药后 6 天相对活力 AUC", 8.4)
    text_at(.018, .881, f"仅周期 MAE  {summary['mae_cycle']:.5f}", 10.4, color=BLUE, weight="bold")
    text_at(.327, .881, f"周期加签名 MAE  {summary['mae_cycle_signature']:.5f}", 10.4, color=RUST, weight="bold")
    text_at(.733, .881, f"Δ  {summary['delta']:+.5f}".replace("-", "−"), 10.4, weight="bold")
    fig.add_artist(Line2D([.018, .981], [.850, .850], transform=fig.transFigure, color="#c5cfd4", lw=.7))
    positions = [(0.096, .296), (.465, .225), (.755, .219)]
    heads = ["留出供者的绝对误差", "加入签名后的误差变化", "删去一人后重验"]
    for letter, (left, width), head in zip("ABC", positions, heads):
        text_at(left, .814, letter, 10.8, weight="bold", color=BLUE)
        text_at(left + .033, .814, head, 8.6, weight="bold")
    h = [Line2D([], [], ls="", marker="o", color=BLUE, mfc="white", ms=4.5),
         Line2D([], [], ls="", marker="s", color=RUST, ms=4.1)]
    fig.legend(h, ["仅周期", "周期加签名"], loc="center left", bbox_to_anchor=(.093, .771),
               frameon=False, borderpad=0, borderaxespad=0, handlelength=.9, handletextpad=.35,
               columnspacing=.8, ncol=2, fontsize=7.5)
    text_at(.465, .771, "Δ > 0 表示加入签名后改善", 7.6, color=GREY)
    text_at(.755, .771, "点线为 18 人总体 Δ", 7.6, color=GREY)
    axes = []
    for left, width in positions:
        ax = fig.add_axes([left, .200, width, .543])
        ax.set_ylim(len(rows) - .4, -.6)
        ax.set_yticks(range(len(rows)))
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e0e6e8", lw=.48)
        for edge in ("left", "top", "right"):
            ax.spines[edge].set_visible(False)
        ax.spines["bottom"].set_color("#a6b0b7")
        ax.tick_params(axis="x", labelsize=7.7, length=2.3, pad=3, color="#9aa8b0")
        ax.tick_params(axis="y", length=0, pad=4, labelsize=7.6)
        axes.append(ax)
    absolute, change, deleted = axes
    absolute.set_yticklabels([r["donor"] + ("*" if r["n_lines"] == "2" else "") for r in rows])
    change.tick_params(labelleft=False)
    deleted.tick_params(labelleft=False)
    for ax in (change, deleted):
        ax.axvline(0, color="#667680", lw=.75, ls="--", zorder=.8)
    deleted.axvline(summary["delta"], color=INK, lw=1.15, ls=":", zorder=.9)
    for i, r in enumerate(rows):
        base, ext = float(r["mae_cycle"]), float(r["mae_cycle_signature"])
        absolute.plot([base, ext], [i - .105, i + .105], lw=.67, color="#8c9ca5", zorder=1)
        absolute.plot(base, i - .105, "o", ms=3.9, mfc="white", mec=BLUE, mew=.95, zorder=3)
        absolute.plot(ext, i + .105, "s", ms=3.5, mfc=RUST, mec=RUST, mew=.55, zorder=2)
        change.plot(float(r["delta"]), i, "o", ms=3.9, mfc=BLUE, mec=BLUE, mew=.5)
        deleted.plot(float(r["delta_after_revalidation"]), i, "D", ms=3.7, mfc=RUST, mec=RUST, mew=.5)
    absolute.set(xlim=(-.012, .414), xticks=[0, .1, .2, .3, .4], xlabel="绝对误差（AUC）")
    change.set(xlim=(-.0615, .023), xticks=[-.06, -.03, 0, .02], xlabel="基线减扩展模型（AUC）")
    deleted.set(xlim=(-.0126, .0008), xticks=[-.012, -.006, 0], xlabel="余下 17 人的总体 Δ（AUC）")
    change.set_xticklabels(["−0.06", "−0.03", "0", "0.02"])
    deleted.set_xticklabels(["−0.012", "−0.006", "0"])
    improved, worsened = summary["n_improved"], summary["n_worse"]
    text_at(.018, .096, f"逐人留出后，{improved} 位供者的误差减小，{worsened} 位增大。Δ 为仅周期减去周期加签名的误差。", 8.0)
    text_at(.018, .060, f"逐一删人并重新验证后，总体 Δ 为 {summary['delete_min']:.5f} 至 {summary['delete_max']:.5f}。".replace("-", "−"), 8.0)
    text_at(.018, .027, "* P19a、P19b 同折留出，先取两株绝对误差的均值，再按供者等权汇总。", 7.6, color=GREY)
    stem = OUT / "Fig3_utrecht_irinotecan"
    fig.savefig(stem.with_suffix(".pdf"), metadata={"Title": "图 3 乌得勒支 PDO 的伊立替康留出预测误差",
                                                      "CreationDate": None, "ModDate": None})
    fig.savefig(stem.with_suffix(".svg"), metadata={"Date": None, "Title": "图 3 乌得勒支 PDO 的伊立替康留出预测误差"})
    fig.savefig(stem.with_suffix(".png"), dpi=450)
    plt.close(fig)


if __name__ == "__main__":
    draw(*load_results())

