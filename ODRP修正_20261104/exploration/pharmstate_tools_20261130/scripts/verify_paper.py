"""Verify the exported paper and supplement against the frozen research tables."""
import csv
import json
import math
import shutil
import subprocess
import unicodedata
from pathlib import Path

TASK = Path(__file__).resolve().parents[1]
MANUSCRIPT = TASK / "manuscript"


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def pdf_pages(path):
    converter = shutil.which("pdftotext")
    raw = subprocess.check_output([converter, "-layout", "-enc", "UTF-8", str(path), "-"])
    pages = raw.decode("utf-8").split("\f")
    if not pages[-1].strip():
        pages.pop()
    return ["".join(unicodedata.normalize("NFKC", page).split()) for page in pages]


def main():
    plotted = read_rows(MANUSCRIPT / "图S16_逐点来源.csv")
    expected_rows = read_rows(TASK / "case/donor_effects.csv")
    primary = {(r["study"], r["unit"], r["model"]): r for r in expected_rows if r["geneset"] == "primary"}
    pairs = {row["unit"]: row for row in read_rows(TASK / "case/auc_pairs.csv")}
    keys = [(r["study"], r["unit"], r["model"]) for r in plotted]
    assert len(keys) == len(set(keys)) and set(keys) == set(primary)
    for key, row in zip(keys, plotted):
        exp = primary[key]
        for name in ("donor", "status", "reason", "high_n", "low_n", "n_genes"):
            assert row[name] == exp[name], (key, name)
        if exp["effect"]:
            assert math.isclose(float(row["effect"]), float(exp["effect"]), abs_tol=1e-12)
        else:
            assert row["effect"] == ""
        if row["study"] == "krieger":
            pair = pairs[row["unit"]]
            assert float(row["auc"]) == float(pair["auc"])
            assert int(float(row["source_row"])) == int(pair["source_row"])
        else:
            assert row["auc"] == row["source_row"] == ""
    paper = pdf_pages(MANUSCRIPT / "作者审阅稿_数据库工具与探索结果.pdf")
    assert all(len(page) > 80 for page in paper)
    all_text = "".join(paper)
    passages = [
        "该研究所有培养株均可测", "补图S16", "−0.50", "+0.0061",
        "+0.0033", "五个交互工具", "PharmStateAtlas本地预览"
    ]
    for text in passages:
        assert text in all_text, text
    supp = pdf_pages(MANUSCRIPT / "图S16_DNA修复与实测药敏.pdf")
    assert len(supp) == 1 and all(name in supp[0] for name in ("Pancreatic", "Colorectal", "AUC"))
    report = {"review_pages": len(paper), "supplement_pages": len(supp),
              "source_rows": len(plotted), "registered_units": len({key[:2] for key in keys}),
              "held_primary_unit_models": sum(r["status"] == "HOLD" for r in plotted),
              "assays_traced": len(pairs), "verified_rendered_passages": passages}
    dest = TASK / "audit/paper_and_figure.json"
    dest.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
