"""Verify the checked-in paper, figure sources, study counts and donor-weighted result."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import runpy
from pathlib import Path

from supplementary_tables import OUTPUT, extract

ROOT = Path(__file__).resolve().parents[1]
REPAIR = ROOT / "PharmState-Research"
MAN = REPAIR / "manuscript"
SITE = ROOT / "PharmState Atlas"
SNAP = SITE / "analysis-data/snapshot"
VERSION = MAN / "utrecht_v3.2_20261130"
SUPP = MAN / "round2_spacing_20261127"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_bytes())


def digest(data):
    return hashlib.sha256(data).hexdigest()


def records(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline="")))


def check_publication():
    with (ROOT / "reproduce/SHA256SUMS.tsv").open(encoding="utf-8", newline="") as fp:
        items = list(csv.DictReader(fp, delimiter="\t"))
    for item in items:
        require(digest((ROOT / item["path"]).read_bytes()) == item["sha256"], item["path"])
    audit = read_json(VERSION / "work/verification.json")
    figure_ids = {str(i) for i in range(1, 7)} | {f"S{i}" for i in range(1, 19)}
    require(audit["pages"] == 35 and set(audit["figure_pages"]) == figure_ids, "v3.2 figure list")
    pdf_stems = {Path(item["path"]).stem for item in items if item["path"].endswith(".pdf")}
    require({f"Figure_{i}" for i in figure_ids} <= pdf_stems, "Individual figure PDF coverage")
    for filename, raw in extract().items():
        require((OUTPUT / filename).read_bytes() == raw, filename)
    for no, expected in [(3, 64), (4, 19), (5, 19)]:
        path, = (SUPP / "补充表").glob(f"S{no}_*.csv")
        require(len(records(path.read_bytes())) == expected, path.name)
    receipt = read_json(MAN / "four_figure_preview_20261130/数值核对.json")
    for name, item in receipt["source_files_relative_to_repair"].items():
        data = (REPAIR / name).read_bytes()
        require(digest(data) == item["sha256"] and len(records(data)) == item["rows"], name)
    print(f"Paper v3.2: 35 pages, 6 main figures, 18 supplementary figures, Tables S1–S5; {len(items)} publication files verified.")


def check_atlas(strict):
    catalog = read_json(SITE / "catalog/r1-table1-20261124-s6.json")
    manifest = read_json(SNAP / "manifest.json")
    require(catalog["release"]["release_id"] == manifest["releaseId"] and
            catalog["release"]["publication_status"] == manifest["publicationStatus"] == "local_preview", "Catalog edition")
    studies = catalog["studies"]
    require(len({r["slug"] for r in studies}) == len(studies) == 11, "Study catalog")
    sources = manifest["sources"]
    require(len(sources) == 21, "Tool input inventory")
    available = 0
    for key, src in sources.items():
        path = Path(src["path"])
        if path.parts[0] == "LumenAtlas":
            path = Path("PharmState Atlas", *path.parts[1:])
        elif path.parts[0] == "ODRP修正_20261104":
            path = Path("PharmState-Research", *path.parts[1:])
        file = ROOT / path
        if not strict and not file.exists() and key == "utrecht-response":
            continue
        require(file.is_file(), f"Missing {path}. For Utrecht run reproduce/restore_utrecht.py first.")
        data = file.read_bytes()
        require(len(data) == src["bytes"] and digest(data) == src["sha256"], str(path))
        available += 1
    for key, payload in manifest["files"].items():
        raw = gzip.decompress((SNAP / payload["filename"]).read_bytes())
        require(digest(raw) == payload["sha256"] and json.loads(raw)["version"] == manifest["version"], key)
    figures = read_json(SITE / "figures/manifest.json")["sources"]
    english = read_json(SITE / "figures/english/manifest.json")
    evidence = read_json(SITE / "evidence/manifest.json")["sources"]
    evidence_studies = {evidence[k]["study_slug"] for k in ("krieger-scores", "krieger-response", "utrecht-response")}
    figure_total = 0
    for panel, src in figures.items():
        filename = Path(src["source_path"]).name
        raw = (SITE / "figures/sources" / filename).read_bytes()
        rows = records(raw)
        require(digest(raw) == src["sha256"] and len(rows) == src["row_count"], filename)
        en = english[panel]
        en_raw = (SITE / "figures/english" / en["filename"]).read_bytes()
        require(digest(en_raw) == en["englishSha256"] and len(records(en_raw)) == len(rows), en["filename"])
        for row in rows:
            code = row.get("dataset_id", "GSE294559")
            evidence_studies.add("krieger" if code == "Krieger2021_PDAC" else code.lower())
        figure_total += len(rows)
    counts = tuple(evidence[k]["row_count"] for k in ("krieger-scores", "krieger-response", "utrecht-response"))
    require((figure_total, *counts) == (483, 132, 72, 60), "Evidence record counts")
    require(evidence_studies <= {r["slug"] for r in studies} and len(evidence_studies) == 7, "Contributing studies")
    definitions = read_json(SITE / "evidence/sources/signatures.json")
    require(len(definitions) == 11 and len({r["drug"] for r in definitions}) == 6, "Signature definitions")
    print(f"Atlas: 11 registered studies, 7 with 747 evidence records; both tool payloads and {available}/21 input files verified.")
    if available < len(sources):
        print("The remaining input is the 60-row Utrecht source. Restore it to enable full source and API checks.")


def check_utrecht():
    reproduce = runpy.run_path(str(SUPP / "核对乌得勒支误差.py"))["reproduce"]
    table, = (SUPP / "补充表").glob("S4_*.csv")
    donors, lines, baseline, extended, delta = reproduce(table)
    require((donors, lines) == (18, 19), "Utrecht units")
    require(tuple(round(v, 5) for v in (baseline, extended, delta)) == (0.10449, 0.11274, -0.00826), "Utrecht MAEs")
    print(f"Utrecht: {donors} donors, {lines} lines. MAE {baseline:.5f} vs {extended:.5f}; baseline minus extended {delta:.5f}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-measurements", action="store_true", help="Also require the restored Utrecht source")
    args = parser.parse_args()
    check_publication()
    check_atlas(args.require_measurements)
    check_utrecht()


if __name__ == "__main__":
    main()
