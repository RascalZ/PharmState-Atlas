"""Draw individual measurements, and effects only when a scoped real analysis exists."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import AUD, FIG, TAB, approved_scope, getj, putj, readcsv, stamp
from matplotlib import font_manager
from PIL import Image


def layout():
    font = Path("C:/Windows/Fonts/msyh.ttc")
    if font.is_file():
        font_manager.fontManager.addfont(str(font))
        matplotlib.rcParams["font.family"] = [
            font_manager.FontProperties(fname=str(font)).get_name(),
            "DejaVu Sans",
        ]
    else:
        matplotlib.rcParams["font.family"] = [
            "Noto Sans CJK SC",
            "Microsoft YaHei",
            "DejaVu Sans",
        ]
    matplotlib.rcParams.update(
        {
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "savefig.facecolor": "white",
        }
    )
    return plt


def panel(a, n):
    a.set_ylim(n - 0.35, -0.65)
    a.tick_params(length=0, pad=4)
    a.set_axisbelow(True)
    a.grid(axis="y", color="#e5e8ea", linewidth=0.55)
    a.spines["left"].set_visible(False)
    a.spines["bottom"].set_color("#7f8b91")


def save(fig, name, source):
    fig.savefig(FIG / (name + ".png"), dpi=300)
    fig.savefig(FIG / (name + ".pdf"))
    plt.close(fig)
    with Image.open(FIG / (name + ".png")) as im:
        meta = {
            "pixels": [im.width, im.height],
            "dpi": list(im.info["dpi"]),
            "format": im.format,
        }
    putj(
        AUD / (name + "_figure.json"),
        dict(
            source=source,
            exported_at=stamp(),
            matplotlib=matplotlib.__version__,
            **meta,
        ),
    )


def blind():
    lines = readcsv(TAB / "blind_line_scores_19.csv")
    fig, ax = plt.subplots(
        1,
        3,
        figsize=(8.9, 7.2),
        sharey=True,
        gridspec_kw={"width_ratios": [1, 1.55, 1.65]},
    )
    fig.subplots_adjust(left=0.11, right=0.96, bottom=0.12, top=0.85, wspace=0.28)
    fig.text(0.045, 0.957, "乌得勒支结直肠 PDO 的逐株测量", fontsize=16, weight="bold")
    fig.text(
        0.046,
        0.91,
        "19 株来自 18 位供者。P19a、P19b 属同一人，在验证中同时留出。",
        fontsize=10,
    )
    for a in ax:
        panel(a, len(lines))
    ax[0].set_yticks(range(len(lines)), [v["pdo"] for v in lines])
    for i, r in enumerate(lines):
        kw = {"s": 34, "edgecolors": "#233c4a", "linewidths": 0.6}
        if r["donor"] == "P19":
            kw.update(marker="s", facecolors="white")
        else:
            kw.update(marker="o", facecolors="#286277")
        ax[0].scatter(int(r["n_s2b"]), i, **kw)
        ax[1].scatter(float(r["cycle_rank"]), i, **kw)
        ax[2].scatter(float(r["signature_rank"]), i, **kw)
    ax[0].set_title("母药记录数", loc="left", fontsize=11)
    ax[1].set_title("周期芯片指标", loc="left", fontsize=11)
    ax[2].set_title("伊立替康签名芯片指标", loc="left", fontsize=11)
    ax[0].set(xlim=(0.2, 6.8), xticks=[1, 2, 3, 4, 5, 6], xlabel="S2b 行数")
    ax[1].set(
        xlim=(0.802, 0.86), xticks=[0.81, 0.83, 0.85], xlabel="158 基因平均分数秩"
    )
    ax[2].axvline(0, color="#657480", lw=0.8, ls="--", zorder=0)
    ax[2].set(
        xlim=(-0.061, 0.026),
        xticks=[-0.05, -0.025, 0, 0.025],
        xlabel="上调臂均秩 − 下调臂均秩",
    )
    fig.text(
        0.046,
        0.028,
        "每点代表一株。19 张芯片均使用相同的 25,971 个基因作排序背景。",
        fontsize=9,
        color="#354752",
    )
    save(fig, "芯片测量与分母", "tables/blind_line_scores_19.csv")


def fitted():
    if not approved_scope():
        return
    from matplotlib.lines import Line2D

    rows = readcsv(TAB / "donor_review_18.csv")
    metrics = getj(AUD / "real_validation.json")
    fig, (absolute, change, deleted) = plt.subplots(
        1,
        3,
        sharey=True,
        figsize=(10.2, 7.3),
        gridspec_kw={"width_ratios": [1.32, 1.08, 1.09]},
    )
    fig.subplots_adjust(left=0.095, right=0.98, bottom=0.145, top=0.802, wspace=0.24)
    fig.text(
        0.046, 0.953, "乌得勒支 PDO 的伊立替康留出预测误差", fontsize=16, weight="bold"
    )
    fig.text(
        0.047,
        0.909,
        f"18 位供者、19 株，按供者等权。仅周期 MAE {metrics['mae_cycle']:.5f}，"
        f"加入签名后 {metrics['mae_cycle_signature']:.5f}，两者相减 {metrics['delta']:+.5f}。",
        fontsize=10,
    )
    blue, rust, grey = "#12596c", "#944223", "#515e68"
    handles = [
        Line2D(
            [],
            [],
            ls="none",
            marker="o",
            color=blue,
            markerfacecolor="white",
            markersize=5,
            label="仅周期",
        ),
        Line2D(
            [],
            [],
            ls="none",
            marker="s",
            color=rust,
            markersize=4.7,
            label="周期加签名",
        ),
        Line2D([], [], ls=":", color=grey, linewidth=1.4, label="完整 18 人的总体差"),
    ]
    fig.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.043, 0.887),
        frameon=False,
        ncol=3,
        columnspacing=1.8,
        handlelength=1.5,
    )
    for ax in (absolute, change, deleted):
        panel(ax, len(rows))
    absolute.set_yticks(
        range(len(rows)),
        [row["donor"] + (" (a/b)" if row["n_lines"] == "2" else "") for row in rows],
    )
    absolute.set_title("A   每位供者的留出绝对误差", loc="left", fontsize=10.5)
    change.set_title("B   加入签名后的误差变化", loc="left", fontsize=10.5)
    deleted.set_title("C   删去该供者后重新验证", loc="left", fontsize=10.5)
    for ax in (change, deleted):
        ax.axvline(0, lw=0.85, ls="--", color=grey)
    deleted.axvline(metrics["delta"], color=grey, lw=1.45, ls=":")
    for i, row in enumerate(rows):
        base, extended = float(row["mae_cycle"]), float(row["mae_cycle_signature"])
        absolute.plot(
            [base, extended], [i - 0.085, i + 0.085], color="#89959b", lw=0.8, zorder=1
        )
        absolute.scatter(
            base,
            i - 0.085,
            marker="o",
            facecolor="white",
            edgecolor=blue,
            lw=1.1,
            s=23,
            zorder=2,
        )
        absolute.scatter(
            extended, i + 0.085, marker="s", color=rust, lw=0.6, s=19, zorder=2
        )
        change.scatter(float(row["delta"]), i, s=26, color=blue)
        deleted.scatter(
            float(row["delta_after_revalidation"]), i, s=25, color=rust, marker="D"
        )
    absolute.set(xlim=(0, 0.405), xticks=[0, 0.1, 0.2, 0.3, 0.4])
    change.set(xlim=(-0.061, 0.0215), xticks=[-0.06, -0.04, -0.02, 0, 0.02])
    deleted.set(xlim=(-0.0123, 0.0006), xticks=[-0.012, -0.008, -0.004, 0])
    absolute.set_xlabel("平均绝对误差（AUC 单位）")
    change.set_xlabel("仅周期减去周期加签名（AUC）")
    deleted.set_xlabel("剩余 17 人的总体误差差（AUC）")
    fig.text(
        0.046,
        0.059,
        "B、C 中正值表示加入签名后误差减小。C 中每个点均从头按供者留出验证。",
        fontsize=9,
    )
    fig.text(
        0.046,
        0.027,
        "终点为 6 天伊立替康母药相对活力 AUC 的逐株中位数。P19a、P19b 同折，先对两株的绝对误差取均值。",
        fontsize=9,
    )
    save(
        fig, "逐供者留出误差", "tables/donor_review_18.csv; audit/real_validation.json"
    )


if __name__ == "__main__":
    layout()
    blind()
    fitted()
