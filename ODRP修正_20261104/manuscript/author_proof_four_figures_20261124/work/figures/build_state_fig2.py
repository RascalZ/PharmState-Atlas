"""Render Figure 2 from the three reviewed figure sources. No scientific models are fitted."""

import csv
import hashlib
import os
import shutil
import tempfile
from pathlib import Path

cache = tempfile.TemporaryDirectory(prefix="odrp-fig2-fonts-")
os.environ["MPLCONFIGDIR"] = cache.name

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

OUT = Path(__file__).resolve().parent
REPAIR = OUT.parents[3]
REVIEWED = REPAIR / "manuscript/r1_r4_integrated_20261124_s6_reviewed/tables"
HASHES = {
    "A": "ab2cb85581a4fbf7be001e1957bcab101abb429a14592e5e03888f362fca0a6d",
    "B": "27ae6460b44f14f59bf43d1d122788774d9632de08590d92e99a428c3e083a06",
    "C": "e3154b19f6cb0179160fe7e5db267770cbc1b492855e6a6e69e75db87302959f",
}
WIDTH, HEIGHT = 165, 192  # millimetres within the A4 text block
NAME = "Fig2_irinotecan_state"
INK = "#20323b"
GRAY = "#475761"
BLUE = "#17637b"
ATAC = "#354e7b"
RUST = "#9b3f20"
CONTROL = "#506f83"
GRID = "#dce4e8"
STUDIES = [
    ("Krieger2021_PDAC", "Krieger  胰腺 PDO"),
    ("GSE173278", "GSE173278  GBM 外植体"),
    ("GSE297148", "GSE297148  HCMI 胰腺 PDO"),
    ("GSE185214", "GSE185214  GBM 类器官"),
    ("GSE214295", "GSE214295  胰胆管 PDO"),
    ("GSE294559", "GSE294559  结直肠肿瘤 PDO"),
]


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def sources():
    panels = []
    for panel, expected_hash in HASHES.items():
        original = REVIEWED / f"Fig1{panel}_source.csv"
        if hashlib.sha256(original.read_bytes()).hexdigest() != expected_hash:
            raise ValueError(f"Frozen source hash differs: {original}")
        rows = read_csv(original)
        upstream = read_csv(REPAIR / rows[0]["source_file"])
        for row in rows:
            source = upstream[int(row["source_line"]) - 2]
            assert all(row[k] == v for k, v in source.items())
        shutil.copyfile(original, OUT / f"Fig2{panel}_source.csv")
        panels.append(rows)
    return panels


def text(fig, x, y, phrase, points=7.1, color=INK, **kwargs):
    return fig.text(x / WIDTH, 1 - y / HEIGHT, phrase, fontsize=points,
                    color=color, va="top", **kwargs)


def heading(fig, y, letter, phrase):
    text(fig, 1, y - 0.3, letter, 12, weight="bold")
    text(fig, 8, y, phrase, 10, weight="bold")


def plot_area(fig, x, top, width, height):
    return fig.add_axes((x / WIDTH, 1 - (top + height) / HEIGHT, width / WIDTH, height / HEIGHT))


def numeric_axis(ax, limits, ticks, label):
    ax.set_xlim(*limits)
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(FuncFormatter(
        lambda v, _: f"{v:.3f}".rstrip("0").rstrip(".").replace("-", "−")))
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.spines["bottom"].set_color("#a8b6be")
    ax.tick_params(axis="x", length=2, width=0.55, pad=1.8, colors=GRAY, labelsize=7)
    ax.tick_params(axis="y", length=0, pad=4.7, colors=INK, labelsize=7)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, lw=0.55)
    ax.axvline(0, color="#73838e", lw=0.7, linestyle=(0, (3, 2)), zorder=1)
    ax.set_xlabel(label, fontsize=7, color=INK, labelpad=3)


def row_label(ax, y, phrase):
    ax.text(1.11, y, phrase, transform=ax.get_yaxis_transform(), va="center", ha="center",
            fontsize=7.7, weight="medium", clip_on=False)


def signed(v):
    return f"{v:+.4f}".replace("-", "−")


def donor_offsets(values):
    """Use vertical offsets for nearby points; the horizontal effect coordinate is untouched."""
    out = [0.0] * len(values)
    occupied = []
    for index, v in sorted(enumerate(values), key=lambda pair: pair[1]):
        for dy in (0, 0.26, -0.26, 0.40, -0.40):
            if all(abs(v - other) >= 0.0038 or abs(dy - prev) >= 0.18 for other, prev in occupied):
                break
        out[index] = dy
        occupied.append((v, dy))
    return out


def panel_a(fig, rows):
    heading(fig, 13, "A", "两法共同高分组与低分组的周期 RNA 差")
    text(fig, 8, 18.5, "6 项研究，47 个培养单位，35 个可评研究内供者位置中有 34 个为正。")
    text(fig, 8, 23.0, "高组 21,912 个、低组 21,940 个细胞或核。", color=GRAY)
    text(fig, 153.0, 24.6, "正向 / 可评", 6.9, ha="center", color=GRAY)
    ax = plot_area(fig, 44, 30, 98, 29)
    numeric_axis(ax, (-0.032, 0.237), [-0.025, 0, 0.05, 0.10, 0.15, 0.20],
                 "164 基因周期 RNA 高减低差  [平均 log1p(CP10k)]")
    selected = [r for r in rows if r["plotted"] == "yes"]
    assert len(selected) == 35 and sum(int(r["n_fit_units"]) for r in selected) == 47
    assert [sum(int(r[k]) for r in selected) for k in ("S", "R")] == [21912, 21940]
    for y, (study, _) in enumerate(STUDIES):
        group = [r for r in selected if r["dataset_id"] == study]
        values = [float(r["effect164"]) for r in group]
        for r, x, dy in zip(group, values, donor_offsets(values)):
            negative = x < 0
            donor = r["donor_id"].split("::")[-1]
            ax.scatter(x, y + dy, marker="s" if negative else "o", color=RUST if negative else BLUE,
                       s=16 if negative else 12, linewidths=0, zorder=3, gid=f"data-A-{study}-{donor}")
            if negative:
                assert donor == "P005"
                ax.annotate(f"P005  {signed(x)}", (x, y + dy), xytext=(4.5, 6.0),
                            textcoords="offset points", fontsize=7.1, color=RUST, va="center")
        row_label(ax, y, f"{sum(v > 0 for v in values)}/{len(values)}")
    ax.set_yticks(range(len(STUDIES)), [label for _, label in STUDIES])
    ax.set_ylim(5.62, -0.62)


def panel_b(fig, rows):
    heading(fig, 73, "B", "用匹配的普通基因表替换分组签名")
    text(fig, 8, 78.5, "周期读数固定。圆点为每套对照的供者等权均值，菱形为伊立替康签名。")
    text(fig, 153.0, 83.1, "达到 / 合格", 6.9, ha="center", color=GRAY)
    ax = plot_area(fig, 44, 88.5, 98, 17.2)
    numeric_axis(ax, (-0.11, 0.206), [-0.10, -0.05, 0, 0.05, 0.10, 0.15, 0.20],
                 "研究内周期 RNA 高减低均值  [平均 log1p(CP10k)]")
    rng = np.random.default_rng(20261123)
    for y, study in enumerate(("Krieger2021_PDAC", "GSE294559")):
        group = [r for r in rows if r["dataset_id"] == study and r["plotted"] == "yes"]
        real, = [float(r["plotted_value"]) for r in group if r["kind"] == "real"]
        ctrls = [float(r["plotted_value"]) for r in group if r["kind"] == "control"]
        assert sum(v >= real for v in ctrls) == 0 and len(ctrls) == (191, 170)[y]
        ax.scatter(ctrls, y + rng.uniform(-0.19, 0.19, len(ctrls)), s=5.9, color=CONTROL,
                   alpha=0.53, linewidths=0, gid=f"data-B-control-{study}", zorder=2)
        ax.scatter(real, y, s=28, marker="D", color=BLUE, edgecolor="white", linewidths=0.5,
                   gid=f"data-B-real-{study}", zorder=4)
        ax.annotate(signed(real), (real, y), xytext=(0, 5), textcoords="offset points", ha="center",
                    va="bottom", weight="bold", color=BLUE, fontsize=7.2)
        row_label(ax, y, f"{sum(v >= real for v in ctrls)}/{len(ctrls)}")
    ax.set_yticks([0, 1], ["Krieger  胰腺 PDO（12 位）", "结直肠肿瘤 PDO（9 位）"])
    ax.set_ylim(-0.55, 1.6)
    text(fig, 8, 118.0, "结直肠通过匹配的名单为 170/199 套，扩展至其他研究的门槛为 190 套。", color=GRAY)
    text(fig, 8, 122.7, "仅在结直肠 9 位供者中固定各法原分组、替换周期读数基因，两法均为 0/199。", color=GRAY)


def panel_c(fig, rows):
    heading(fig, 131.5, "C", "同一批结直肠肿瘤 PDO 核的 RNA 与 E2F 样位点开放")
    text(fig, 8, 137.0, "同 9 位供者，RNA 比较高/低组为 6,543/6,518 核。联合筛选后为 5,446/5,470 核。")
    text(fig, 8, 141.5, "两项读数均为正的供者有 7/9 位。方块标出方向为负的读数。", color=GRAY)
    assert len(rows) == 9 and [sum(int(r[k]) for r in rows) for k in ("S","R")] == [5446,5470]
    assert sum(min(float(r["same_RNA_M2"]), float(r["same_ATAC_Z_M2"])) > 0 for r in rows) == 7
    data = (
        ("same_RNA_M2", 17.5, 62, "周期 RNA", "高减低差  [平均 log1p(CP10k)]",
         (-0.024, 0.199), [0, 0.05, 0.10, 0.15], BLUE),
        ("same_ATAC_Z_M2", 97.0, 64, "E2F1 样位点开放（MA0024.3）", "高减低差  [chromVAR Z]",
         (-0.10, 0.63), [0, 0.15, 0.30, 0.45, 0.60], ATAC),
    )
    for field, left, width, title, label, limits, ticks, color in data:
        text(fig, left, 148.2, title, points=8, weight="bold")
        ax = plot_area(fig, left, 153.2, width, 27.4)
        numeric_axis(ax, limits, ticks, label)
        for y, r in enumerate(rows):
            x = float(r[field])
            ax.axhline(y, lw=0.42, color=GRID, zorder=0)
            ax.scatter(x, y, marker="s" if x < 0 else "o", s=16 if x < 0 else 14,
                       color=RUST if x < 0 else color, zorder=3, linewidths=0,
                       gid=f"data-C-{field}-{r['donor']}")
            if x < 0:
                ax.annotate(signed(x), (x,y), xytext=(4.5,0), textcoords="offset points", color=RUST,
                            va="center", fontsize=7, bbox={"facecolor":"white","edgecolor":"none","pad":0.45})
        ax.set_ylim(8.55, -0.55)
        ax.set_yticks(range(9), [r["donor"] for r in rows])
        if field == "same_ATAC_Z_M2":
            ax.tick_params(axis="y", labelleft=False)


def main():
    a, b, c = sources()
    style = {
        "font.family": "Microsoft YaHei", "font.size": 7.2, "text.color": INK,
        "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "odrp-four-fig2",
        "axes.unicode_minus": True, "savefig.facecolor": "white",
    }
    with plt.rc_context(style):
        fig = plt.figure(figsize=(WIDTH / 25.4, HEIGHT / 25.4), facecolor="white")
        text(fig, 1, 2.0, "图 2　伊立替康签名分组、周期 RNA 与染色质开放", 12.5, weight="bold")
        panel_a(fig, a)
        panel_b(fig, b)
        panel_c(fig, c)
        fig.savefig(OUT / f"{NAME}.svg", metadata={"Date":None, "Title":"图 2　伊立替康与周期 RNA"})
        fig.savefig(OUT / f"{NAME}.pdf", metadata={"CreationDate":None, "ModDate":None,
                                                    "Title":"图 2　伊立替康与周期 RNA"})
        fig.savefig(OUT / f"{NAME}.png", dpi=360)
        plt.close(fig)


if __name__ == "__main__":
    main()
