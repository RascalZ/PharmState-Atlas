"""Render Fig. 1 at its intended Word size from the frozen R2-S1 source tables.

Rebuild on the project workstation with D:/Env/python3/python.exe -B -X utf8
and this script's absolute path. Writes Fig1_signature_groups in PDF, PNG and SVG.
The panel definitions and metrics follow author_proof_20261124/work/figures/scripts/build_figures.py.
"""
import csv
import hashlib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent
PROJECT = OUT.parents[3]
SOURCE = PROJECT / "manuscript/author_proof_20261124/work/figures/sources"
DIGESTS = {
    "A_methods": "d6b110f88d27f95f74528bcc35c2f3632a248d45709978b95974f74a6b4de755",
    "B_source_pairs": "06127e329e6e9af510995ada1820fb360b20786d2dd8dc76ca79a5d01107aaff",
    "B_gene_effect_note": "cad8d35bb69e40c2a1125c42f9ca3fe6a2d28149759137899a993938f1bf40be",
    "C_control_pairs": "ec885c301458620c6c2e466c2a72fffbb75473b118fb31aafbbfe9384f806207",
    "D_measured_AUC": "7fc5a3ef85cf75776b4e642710243d1c6b96fb25de517f38ffe9d86583abd848",
}
NAMES = {"5-fu": "5-FU", "erlotinib": "厄洛替尼", "gemcitabine": "吉西他滨",
         "irinotecan": "伊立替康", "oxaliplatin": "奥沙利铂", "paclitaxel": "紫杉醇"}
W_MM, H_MM = 165, 179
INK, BLUE, RUST, GREY, RULE = "#1d2935", "#0d6078", "#9e481c", "#475660", "#dce2e5"


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def load_frozen():
    tables = {}
    predecessors = {}
    for suffix, digest in DIGESTS.items():
        path = SOURCE / f"R2-S1_{suffix}.csv"
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Frozen source fingerprint changed: {path}")
        rows = read_csv(path)
        for item in rows:
            parent = PROJECT / item["source_file"]
            if parent not in predecessors:
                predecessors[parent] = read_csv(parent)
            original = predecessors[parent][int(item["source_line"]) - 2]
            for key in original.keys() & item.keys():
                if original[key] != item[key]:
                    raise ValueError(f"Value mismatch at {parent}:{item['source_line']}, {key}")
        tables[suffix] = rows
    a, b, c, d = (tables[k] for k in ("A_methods", "B_source_pairs", "C_control_pairs", "D_measured_AUC"))
    assert len(a) == 11 and {r["drug"] for r in a} == set(NAMES)
    assert sum(r["primary"] == "True" for r in a) == 6
    assert len(b) == 10 and len({r["signature_id"] for r in b}) == 5
    assert {r["method"] for r in b} == {"UCell", "Beyondcell"}
    assert all(r["n_PDO"] == "12" for r in a + b + d)
    assert len(c) == 2 and all(r["n_complete"] == r["B"] == "199" and r["n_missing"] == "0" for r in c)
    assert len(d) == 2 and all(r["n_drugs"] == "6" and r["endpoint"] == "proliferation_inhibition_AUC" for r in d)
    return a, b, tables["B_gene_effect_note"][0], c, d


def build():
    a, b, gene, c, d = load_frozen()
    for name in ("msyh.ttc", "msyhbd.ttc"):
        font_manager.fontManager.addfont(str(Path("C:/Windows/Fonts") / name))
    face = font_manager.FontProperties(fname="C:/Windows/Fonts/msyh.ttc").get_name()
    plt.rcParams.update({"font.family": face, "font.size": 7.5, "text.color": INK,
                         "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white"})
    fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4), facecolor="white")
    # Coordinates use millimetres from the upper left corner of the final page.
    xf = lambda x: x / W_MM
    yf = lambda y: 1 - y / H_MM
    marks = []

    def text(x, y, s, size=7.5, **kwargs):
        return fig.text(xf(x), yf(y), s, fontsize=size, va="center", **kwargs)

    def line(x1, y1, x2, y2, color=RULE, lw=.42, **kwargs):
        artist = Line2D([xf(x1), xf(x2)], [yf(y1), yf(y2)], transform=fig.transFigure,
                        c=color, lw=lw, solid_capstyle="butt", **kwargs)
        fig.add_artist(artist)

    def panel(x, y, label, title):
        text(x, y, label, 10.4, color=BLUE, weight="bold")
        text(x + 6.1, y, title, 9.7, weight="bold")

    def scale(left, right, lower=0, upper=1):
        return lambda v: left + (float(v) - lower) / (upper - lower) * (right - left)

    def ticks(xmap, ticks_values, labels, top, bottom):
        for val, label in zip(ticks_values, labels):
            x = xmap(val)
            line(x, top, x, bottom, zorder=0)
            text(x, bottom + 2.4, label, 7.1, ha="center", color=GREY)
        line(xmap(ticks_values[0]), bottom, xmap(ticks_values[-1]), bottom, color="#aebac0", zorder=0)

    def mark(panel_code, xmap, y, row, fields, color, symbol):
        center, lower, upper = (float(row[key]) for key in fields)
        if not lower <= center <= upper:
            raise ValueError(f"Invalid plotted interval: {row}")
        line(xmap(lower), y, xmap(upper), y, color, 1.12, zorder=2)
        fig.add_artist(Line2D([xf(xmap(center))], [yf(y)], transform=fig.transFigure,
                              marker=symbol, linestyle="none", markersize=4.0,
                              markerfacecolor="white" if symbol == "s" else color,
                              markeredgecolor=color, markeredgewidth=.95, zorder=3))
        marks.append((panel_code, xmap(center), xmap(lower), xmap(upper), y))

    def median_fields(prefix):
        return tuple(prefix + "_" + k for k in ("median", "min", "max"))

    x1, x2 = scale(55, 100), scale(115, 160)
    unit_ticks = [0, .25, .5, .75, 1]
    unit_labels = ["0", "0.25", "0.50", "0.75", "1"]

    text(3, 5, "图 1", 11.5, weight="bold", color=BLUE)
    text(15, 5, "先导胰腺类器官的签名分组、来源与实测药敏", 11.5, weight="bold")
    text(3, 11.4, "Krieger 队列，12 位 PDAC 供者各 1 株 PDO。高组取单位内有限分数严格高于第 75 百分位的细胞。", 7.6, color=GREY)
    line(3, 15.3, 162, 15.3)
    panel(3, 20.1, "A", "固定签名，比较 UCell 与 Beyondcell")
    text(3, 26.1, "药物", weight="bold")
    text(24, 26.1, "签名来源", weight="bold")
    text(77.5, 26.1, "细胞分数秩相关（ρ）", ha="center", color=BLUE, weight="bold")
    text(137.5, 26.1, "高组 Jaccard 系数", ha="center", color=RUST, weight="bold")
    ys_a = [30.9 + 3.82 * i for i in range(len(a))]
    for axis in (x1, x2):
        ticks(axis, unit_ticks, unit_labels, ys_a[0]-1.5, ys_a[-1]+2.1)
    for i, (row, y) in enumerate(zip(a, ys_a)):
        if i == 0 or row["drug"] != a[i-1]["drug"]:
            text(3, y, NAMES[row["drug"]])
            if i:
                line(3, y-1.91, 47, y-1.91, lw=.32)
        text(24, y, row["source"] + (" *" if row["primary"] == "True" else ""))
        mark("A", x1, y, row, median_fields("rho"), BLUE, "o")
        mark("A", x2, y, row, median_fields("S_jaccard"), RUST, "s")
    text(3, 78.1, "A、B 的点为 12 位供者的中位数，横线为最小至最大值。* 为各药预设主签名。", 7.25, color=GREY)
    text(3, 82.1, "高组 Jaccard 系数为共同可评分细胞中两高组交集的细胞数除以并集的细胞数。", 7.25, color=GREY)
    line(3, 85.4, 162, 85.4)

    panel(3, 89.8, "B", "固定评分方法，比较两个签名来源的高组 Jaccard 系数")
    text(3, 95.5, "药物", weight="bold")
    text(23, 95.5, "来源配对", weight="bold")
    text(77.5, 95.5, "UCell", ha="center", color=BLUE, weight="bold")
    text(137.5, 95.5, "Beyondcell", ha="center", color=RUST, weight="bold")
    pairs = list(dict.fromkeys(row["signature_id"] for row in b))
    pair_methods = {(r["signature_id"], r["method"]): r for r in b}
    ys_b = [100.4 + i * 4.0 for i in range(len(pairs))]
    for axis in (x1, x2):
        ticks(axis, unit_ticks, unit_labels, ys_b[0]-1.8, ys_b[-1]+2.1)
    for sid, y in zip(pairs, ys_b):
        row = pair_methods[sid, "UCell"]
        text(3, y, NAMES[row["drug"]])
        text(23, y, row["primary_source"] + " / " + row["source"])
        mark("B", x1, y, row, median_fields("S_jaccard"), BLUE, "o")
        mark("B", x2, y, pair_methods[sid, "Beyondcell"], median_fields("S_jaccard"), RUST, "s")
    pac = next(r for r in b if r["drug"] == "paclitaxel" and r["method"] == "Beyondcell")
    text(3, 126.7, f"紫杉醇两来源的 Beyondcell 高组 Jaccard 为 {float(pac['S_jaccard_median']):.3f}。"
                      f"{int(gene['n_common_genes']):,} 个共同基因的合并 logFC 秩相关为 "
                      f"{float(gene['rho_logFC']):.3f}。".replace("-", "−"), 7.25, color=GREY)
    line(3, 130.3, 162, 130.3)

    panel(3, 135.3, "C", "紫杉醇匹配对照达到真实指标的比例")
    panel(84, 135.3, "D", "签名分数与增殖抑制 AUC 的相关")
    text(3, 140.9, f"每类 199 对基因表，真实签名 16 项 NES 中最低为 {float(c[0]['real_T']):.4f}。", 7.2)
    text(84, 140.9, "72 小时单药读数，按药计算供者间 Spearman ρ，再对六药等权平均。", 7.2)
    xc, xd = scale(32, 76), scale(108, 157, -.5, .5)
    ticks(xc, unit_ticks, ["0%", "25%", "50%", "75%", "100%"], 146.7, 161.2)
    ticks(xd, [-.5, -.25, 0, .25, .5], ["−0.50", "−0.25", "0", "+0.25", "+0.50"], 146.7, 161.2)
    line(xd(0), 146.7, xd(0), 161.2, color="#73828b", lw=.60, ls="--")
    for row, y, label in zip(c, (150.2, 157.6), ("表达与检出匹配", "再匹配周期相关性")):
        text(3, y, label, 7.3)
        mark("C", xc, y, row, ("observed_exceedance_fraction", "MC95_lower_observed", "MC95_upper_observed"), INK, "D")
        text(xc(row["MC95_upper_observed"])+1.7, y, f"{row['n_observed_at_least_real']}/{row['B']}", 7.35, weight="bold")
    for row, y, method, col, marker in zip(d, (150.2,157.6), ("UCell","Beyondcell"), (BLUE,RUST), ("o","s")):
        text(84, y, method, 7.4)
        mark("D", xd, y, row, ("mean_spearman_rho", "ci95_low", "ci95_high"), col, marker)
        text(xd(row["mean_spearman_rho"])-.7, y-2.7, f"{float(row['mean_spearman_rho']):+.3f}", 7.15, color=col)
    text(3, 168.5, "达到或超过真实指标的对照比例", 7.45, weight="bold")
    text(84, 168.5, "六药平均 Spearman ρ", 7.45, weight="bold")
    text(3, 173.5, "横线为对照抽样的 95% 蒙特卡洛区间。", 7.25, color=GREY)
    text(84, 173.5, "横线为 12 位供者配对重抽样的 95% 区间。", 7.25, color=GREY)

    assert [sum(item[0] == key for item in marks) for key in "ABCD"] == [22, 10, 2, 2]
    fig.canvas.draw()
    for label in fig.texts:
        bounds = label.get_window_extent(fig.canvas.get_renderer())
        assert fig.bbox.contains(bounds.x0, bounds.y0) and fig.bbox.contains(bounds.x1, bounds.y1), label.get_text()
        assert label.get_fontsize() >= 7.0
    stem = OUT / "Fig1_signature_groups"
    fig.savefig(stem.with_suffix(".pdf"), metadata={"Title": "图 1　先导胰腺类器官的签名分组、来源与实测药敏",
                "CreationDate": None, "ModDate": None})
    fig.savefig(stem.with_suffix(".png"), dpi=450)
    fig.savefig(stem.with_suffix(".svg"), metadata={"Date": None})
    plt.close(fig)
    return marks



def verify_exports():
    """Read the PDF back through Poppler and convert vector coordinates to source units."""
    import re
    import subprocess
    import xml.etree.ElementTree as ET

    import pypdfium2 as pdfium
    from PIL import Image

    stem = OUT / "Fig1_signature_groups"
    pdf = stem.with_suffix(".pdf")
    with pdfium.PdfDocument(pdf) as doc:
        assert len(doc) == 1
        page = doc[0]
        w, h = page.get_size()
        assert abs(w * 25.4 / 72 - W_MM) < .005 and abs(h * 25.4 / 72 - H_MM) < .005
        assert not list(page.get_objects(filter=[pdfium.raw.FPDF_PAGEOBJ_IMAGE]))
        text_page = page.get_textpage()
        txt = "".join(text_page.get_text_bounded().split())
        text_page.close()
        for phrase in ("图1", "UCell", "Beyondcell", "12位", "16,249", "4/199", "78/199", "0.101", "0.458", "1.3663", "+0.079", "+0.065"):
            assert phrase in txt, phrase
        assert "R2-S1" not in txt
        bitmap = page.render(scale=1.0)
        assert bitmap.to_pil().convert("L").getextrema()[0] < 50
        bitmap.close()
    with Image.open(stem.with_suffix(".png")) as img:
        img.load()
        assert all(abs(dpi - 450) < 1 for dpi in img.info["dpi"])
        assert all(abs(px - mm * 450 / 25.4) < 1 for px, mm in zip(img.size, (W_MM, H_MM)))
        pixels = img.size
    editable = ET.parse(stem.with_suffix(".svg"))
    assert len(editable.findall(".//{http://www.w3.org/2000/svg}text")) >= 75

    # Cairo's output identifies content by paths. The observed grid provides the
    # scale independently of the numerical transform used to draw the figure.
    vector = ET.fromstring(subprocess.run(["pdftocairo", "-svg", "-", "-"], input=pdf.read_bytes(),
                                         check=True, capture_output=True).stdout)
    grid, dots, ends = {}, {}, {}
    num = r"[-+]?(?:\d*\.\d+|\d+)(?:[Ee][-+]?\d+)?"
    for p in vector.iter("{http://www.w3.org/2000/svg}path"):
        width = p.get("stroke-width")
        if width not in ("0.95", "1.12", "0.42"):
            continue
        pts = [(float(x), float(y)) for x, y in re.findall(f"({num})\\s+({num})", p.get("d", ""))]
        if not pts:
            continue
        if p.get("transform"):
            aa, bb, cc, dd, ee, ff = map(float, re.findall(num, p.get("transform")))
            pts = [(aa*x+cc*y+ee, bb*x+dd*y+ff) for x, y in pts]
        xs, ys = zip(*pts)
        x, y = (min(xs)+max(xs))/2, (min(ys)+max(ys))/2
        level = "A" if y/h < .47 else "B" if y/h < .73 else "lower"
        side = "left" if x/w < (.65 if level != "lower" else .5) else "right"
        key = (level, side)
        if width == "0.42" and len(pts) == 2 and max(xs)-min(xs) < .003:
            grid.setdefault(key, []).append(x)
        elif width == "0.95":
            dots.setdefault(key, []).append((y, x, p.get("stroke")))
        elif width == "1.12":
            assert len(pts) == 2 and max(ys)-min(ys) < .003
            ends.setdefault(key, []).append((y, min(xs), max(xs), p.get("stroke")))

    a, b, _, c, d = load_frozen()
    def triplets(rows, keys):
        return [tuple(float(r[k]) for k in keys) for r in rows]
    jaccard = ("S_jaccard_median", "S_jaccard_min", "S_jaccard_max")
    expected = {
        ("A", "left"): triplets(a, ("rho_median", "rho_min", "rho_max")),
        ("A", "right"): triplets(a, jaccard),
        ("B", "left"): triplets([r for r in b if r["method"] == "UCell"], jaccard),
        ("B", "right"): triplets([r for r in b if r["method"] == "Beyondcell"], jaccard),
        ("lower", "left"): triplets(c, ("observed_exceedance_fraction", "MC95_lower_observed", "MC95_upper_observed")),
        ("lower", "right"): triplets(d, ("mean_spearman_rho", "ci95_low", "ci95_high")),
    }
    errors = []
    for key, rows in expected.items():
        positions = sorted(grid[key])
        assert len(positions) == 5 and len(dots[key]) == len(ends[key]) == len(rows), key
        x0, x1 = positions[0], positions[-1]
        offset = -.5 if key == ("lower", "right") else 0
        points = zip(sorted(dots[key]), sorted(ends[key]), rows)
        for (y, mid, col), (y2, lo, hi, col2), source in points:
            assert abs(y-y2) < .015 and col == col2
            errors.extend(abs((v-x0)/(x1-x0) + offset - ref) for v, ref in zip((mid,lo,hi),source))
    assert len(errors) == 108 and max(errors) < .00009, max(errors)
    print(f"Verified exported PDF: 36 points / 72 endpoints, maximum error {max(errors):.8f}; "
          f"one vector page, PNG {pixels[0]} × {pixels[1]} px, 450 dpi, editable SVG.")


if __name__ == "__main__":
    plotted = build()
    print(f"Rendered {len(plotted)} points and {2*len(plotted)} endpoints at {W_MM} × {H_MM} mm.")
    verify_exports()

