"""Independently read the exported vectors, without importing the figure builder."""

import csv
import hashlib
import json
import re
import runpy
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import Image

OUT = Path(__file__).resolve().parent
BASE = OUT.parents[3]
REVIEW = BASE / "manuscript/r1_r4_integrated_20261124_s6_reviewed"
STEM = "Fig2_irinotecan_state"


def output(command, *args):
    return subprocess.check_output([command, *map(str, args)], cwd=OUT)


def rows(panel):
    with (OUT / f"Fig2{panel}_source.csv").open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify():
    # Reuse the reviewed PDF reader only for generic vector geometry and tick calibration.
    reader = runpy.run_path(str(REVIEW / "checks/verify_pdf_points.py"))
    pdf = OUT / f"{STEM}.pdf"
    root = ET.fromstring(output("pdftocairo", "-svg", pdf, "-"))
    paths = [el for el in root.iter() if el.tag.endswith("}path")]
    blue, rust, control, atac = "17637b", "9b3f20", "506f83", "354e7b"
    grid, points = reader["get_grid_and_points"](paths, {blue,rust,control,atac}, "dce4e8")
    value = reader["values_from_grid"]
    compare = reader["compare_pairs"]
    assert [len(xs) for _, _, xs in grid] == [6, 7, 9] and len(points) == 416
    results = {}
    top, bottom, xs = grid[0]
    step = (bottom - top) / 6.24
    studies = ["Krieger2021_PDAC", "GSE173278", "GSE297148", "GSE185214", "GSE214295", "GSE294559"]
    for i, study in enumerate(studies):
        y = top + (i + 0.62) * step
        expected = [float(r["effect164"]) for r in rows("A") if r["dataset_id"] == study and r["plotted"] == "yes"]
        values = []
        for x, py, fill, shape in points:
            if abs(py-y) < 0.46 * step:
                v = value(xs, [-0.025, 0, 0.05, 0.10, 0.15, 0.20], x)
                assert (fill, shape) == ((rust, "polygon") if v < 0 else (blue, "circle"))
                values.append(v)
        results["A " + study] = compare(values, expected, study, 2e-5)

    top, bottom, xs = grid[1]
    step = (bottom-top) / 2.15
    for i, study in enumerate(["GSE294559", "Krieger2021_PDAC"]):
        y = top + (i + 0.6) * step
        for kind, color, shape in [("control",control,"circle"), ("real",blue,"polygon")]:
            values = [value(xs, [-0.1, -0.05, 0, 0.05, 0.10, 0.15, 0.20], x)
                      for x, py, fill, marker in points if abs(py-y) < 0.25*step and (fill,marker) == (color,shape)]
            expected = [float(r["plotted_value"]) for r in rows("B")
                        if r["dataset_id"] == study and r["plotted"] == "yes" and r["kind"] == kind]
            results["B " + study + " " + kind] = compare(values, expected, study, 2e-5)

    top, bottom, xs = grid[2]
    step = (bottom-top) / 9.1
    for field, xgrid, ticks, color in (("same_RNA_M2", xs[:4], [0,0.05,0.10,0.15], blue),
                                      ("same_ATAC_Z_M2", xs[4:], [0,0.15,0.30,0.45,0.60], atac)):
        errors = []
        for i, row in enumerate(rows("C")):
            y = top + (i + 0.55)*step
            (x, fill, shape), = [(x,fill,sh) for x,py,fill,sh in points
                                 if abs(py-y)<0.2*step and ((x < (xs[3]+xs[4])/2) == (color == blue))]
            expected = float(row[field])
            assert (fill,shape) == ((rust,"polygon") if expected < 0 else (color,"circle"))
            errors.append(abs(value(xgrid, ticks, x) - expected))
        assert max(errors) < 2e-5
        results["C " + field] = {"points": len(errors), "max_abs_error":max(errors)}

    text = output("pdftotext", "-layout", pdf, "-").decode("utf-8")
    compressed = re.sub(r"\s+","",text)
    for needle in ("图2", "21,912", "21,940", "P005", "−0.0053", "0/170", "0/191", "0/199",
                   "6,543/6,518", "5,446/5,470", "7/9", "−0.0044", "−0.0419"):
        assert needle in compressed, needle
    assert "图1" not in compressed
    svg = ET.parse(OUT / f"{STEM}.svg")
    ns = {"svg":"http://www.w3.org/2000/svg"}
    text_count = len(svg.findall(".//svg:text", ns))
    assert text_count >= 65 and not svg.findall(".//svg:image", ns)
    old_pdf = REVIEW / "figures/Fig1_irinotecan_R3.pdf"
    for drawing in (old_pdf, pdf):
        assert not re.search(rb"^\s*1\s+\d+\s+", output("pdfimages", "-list", drawing), re.MULTILINE)
    info = output("pdfinfo", pdf).decode("utf-8",errors="replace")
    assert re.search(r"^Pages:\s+1\s*$",info,re.MULTILINE)
    with Image.open(OUT / f"{STEM}.png") as im:
        size, dpi = im.size, im.info["dpi"]
        im.verify()
    assert size == (2338,2721) and min(dpi) > 359
    report = {
        "figure":2, "comparison":"exported PDF geometry against unrounded reviewed source rows",
        "read_back":results, "verified_data_points":sum(r["points"] for r in results.values()),
        "size_mm":[165,192], "png_pixels":size, "png_dpi":dpi, "editable_svg_text_nodes":text_count,
        "source_and_delivered_pdf_raster_images":0,
        "inputs":{f"Fig2{panel}_source.csv":sha(OUT / f"Fig2{panel}_source.csv") for panel in "ABC"},
        "outputs":{suffix:sha(OUT / f"{STEM}.{suffix}") for suffix in ("pdf","png","svg")},
    }
    (OUT / "Fig2_verification.json").write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(f"Read back {report['verified_data_points']} PDF data points; {text_count} editable SVG text nodes.")


if __name__ == "__main__":
    verify()
