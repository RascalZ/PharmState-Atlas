"""Source/denominator audit for author-reported Utrecht compound 1088 AUC. No modelling."""
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
import zipfile
from collections import Counter
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET

import openpyxl

from fetch_public import ROOT, SRC, LOG


PROJECT = ROOT.parents[1]
PRIOR = ROOT.parent / "group_round1_iri_drug_response_20261123"
ARCHIVE = PRIOR / "sources/PMC6428276"
PRIMARY = ARCHIVE / "NIHMS82103-supplement-Supp_Table_S2.xlsx"
PRIOR_RECORDS = PRIOR / "tables/utrecht_parent_records.csv"
R_READBACK = PRIOR / "audit/independent_utrecht_readback.csv"
DOC = SRC / "cell_2015_extended.pdf"
GARNETT = SRC / "garnett_2012.xml"
VALIDATION = SRC / "validation_table_S5.xlsx"
TABLES = ROOT / "tables"


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_rows(name, rows):
    with (TABLES / name).open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def pages(file, page):
    exe = Path("C:/poppler/Library/bin/pdftotext.exe")
    command = str(exe) if exe.is_file() else shutil.which("pdftotext")
    if not command:
        raise RuntimeError("pdftotext is required for the publication-page checks")
    text = subprocess.check_output([command, "-f", str(page), "-l", str(page), "-raw", "-enc", "UTF-8", str(file), "-"])
    return " ".join(text.decode("utf-8").split())


def publication():
    manuscript = ET.parse(PRIOR / "sources/PMC6428276.xml")
    assert manuscript.findtext(".//article-meta/article-id[@pub-id-type='doi']") == "10.1016/j.cell.2015.03.053"
    text = " ".join(" ".join("".join(p.itertext()).split()) for p in manuscript.findall(".//body//p"))
    for exact in ("5-point 4-fold dilution series", "following 6 days", "CellTiter-Glo", "(Table S2B)",
                  "separate plates", "11 of the original 83 compounds", "Table S5 and Figure S7"):
        assert exact in text, exact
    supplement = pages(DOC, 17)
    for exact in ("median responses", "trapezoid rule", "between the lowest and highest concentrations",
                  "fraction of the rectangle", "Imax and Imin", "7-point, 3-fold dilution series"):
        assert exact in supplement, exact
    with zipfile.ZipFile(SRC / "methods_2015.docx") as docx:
        word = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
        xml = ET.fromstring(docx.read("word/document.xml"))
        paragraphs = [" ".join("".join(p.itertext()).split()) for p in xml.iter(word + "p")]
        assert paragraphs[99] == "Curve fitting of drug sensitivity data"
        assert paragraphs[100] in supplement and paragraphs[100].startswith("The p percentage responses")
        assert "7-point, 3-fold dilution series" in paragraphs[106]
        assert "validation screen" in paragraphs[47] and "S5" in paragraphs[47]
    assert "1-AUC" in pages(DOC, 8) and "technical replicates" in pages(DOC, 8)
    assert "seven figures, five tables, and one data file" in pages(DOC, 12)
    methods_paper = ET.parse(GARNETT)
    section = methods_paper.find(".//sec[@id='S15']")
    method = " ".join(" ".join("".join(p.itertext()).split()) for p in section.findall("p"))
    for exact in ("drug-free positive controls", "negative (no cells) controls", "Technical replicate intensity responses were averaged",
                  "Imax and Imin are the mean intensities", "lc denotes the log-concentration", "Markov Chain Monte Carlo"):
        assert exact in method, exact
    assert "untreated wells" in pages(SRC / "garnett_supp2.pdf", 2)
    gdsc = (SRC / "gdsc_readme.txt").read_text(encoding="utf-8")
    assert "non-linear mixed effects model" in gdsc and "2016" in gdsc
    return {"2015_DOI": "10.1016/j.cell.2015.03.053", "Garnett_DOI": "10.1038/nature11005",
            "published_extended_methods_page": "S3", "combined_pdf_page_1_based": 17,
            "primary_assay_pages": [937,939,942,943], "Garnett_online_methods_JATS_ID": section.get("id")}


def publication_inventory():
    catalogue = load_json(SRC / "public_archive_2015.json")
    files = {}
    def visit(node):
        if isinstance(node, dict):
            if node.get("type") == "file":
                assert node["path"] not in files
                files[node["path"]] = int(node["size"])
            for value in node.values():
                visit(value)
        if isinstance(node, list):
            for value in node:
                visit(value)
    visit(catalogue["section"])
    assert catalogue["accno"] == "S-EPMC6428276" and len(files) == load_json(SRC / "study_info_2015.json")["files"] == 16
    assert files[PRIMARY.name] == PRIMARY.stat().st_size
    assert files["NIHMS82103-supplement-Supp_Table_S5.xlsx"] == VALIDATION.stat().st_size
    assert sha(SRC / "biostudies_S2.xlsx") == sha(PRIMARY)
    assert sha(SRC / "biostudies_S5.xlsx") == sha(SRC / "biostudies_S6.xlsx") == sha(VALIDATION)
    return files


def validation_screen():
    workbook = openpyxl.load_workbook(VALIDATION, read_only=True, data_only=True)
    summaries = []
    try:
        for name in ["Run 1", "Run 2"]:
            sheet = workbook[name]
            rows = [r for r in sheet.values if isinstance(r[1], int)]
            drugs = {r[1]: r[2] for r in rows}
            assert 1088 not in drugs and all("irinotecan" not in d.casefold() for d in drugs.values())
            summaries.append({"screen_sheet": name, "parameter_rows": len(rows), "distinct_drug_IDs": len(drugs),
                              "organoid_names": len({r[0] for r in rows}), "irinotecan_1088_rows": 0,
                              "drug_IDs_and_names": " | ".join(f"{k} {drugs[k]}" for k in sorted(drugs))})
        other = [ws for ws in workbook if ws.title not in {"Run 1","Run 2"}]
        assert all(cell is None for ws in other for row in ws.values for cell in row)
    finally:
        workbook.close()
    assert [(s["parameter_rows"], s["distinct_drug_IDs"]) for s in summaries] == [(621,9),(480,10)]
    return summaries


def published_endpoints():
    frozen = csv_rows(PRIOR_RECORDS)
    by_row = {int(row["source_xlsx_row"]): row for row in frozen}
    assert len(frozen) == len(by_row) == 60
    workbook = openpyxl.load_workbook(PRIMARY, read_only=True, data_only=True)
    dose_grid = [Decimal(5) / 4**j for j in reversed(range(5))]
    rows = []
    try:
        assert workbook.sheetnames == ["Supplemental Table S2a", "Supplemental Table S2b"]
        s2a, s2b = workbook.worksheets
        labels = [(i,r[:5]) for i,r in enumerate(s2a.values,1) if r[0] == 1088]
        assert labels == [(46, (1088, "Irinotecan trihydrochloride", "TOP1", 5, "CU"))]
        assert [s2b.cell(1,c).value for c in range(1,8)] == ["Organoid","Drug_ID","Drug Name","Max_conc","IC50","BETA","AUC"]
        assert s2b["I8"].value == "AUC" and s2b["J8"].value == "Area under the curve"
        parameter_count = 0
        drug_ids = set()
        for i, row in enumerate(s2b.values, 1):
            if isinstance(row[1], int):
                parameter_count += 1
                drug_ids.add(row[1])
            if row[1] != 1088:
                continue
            old = by_row[i]
            line, ident, name, maximum = row[:4]
            auc = row[6]
            assert (line, str(ident), name) == (old["screen_organoid"], old["drug_id"], old["drug_label_screen"])
            assert line == old["tumor_line_key"] and re.fullmatch(r"P\d+[ab]?", line)
            assert old["donor"] == re.match(r"P\d+", line).group()
            assert int(old["max_concentration_uM"]) == maximum == 5
            assert math.isfinite(auc) and 0 <= auc <= 1
            assert Decimal(str(auc)) == Decimal(old["source_AUC"])
            rows.append({"S2b_excel_row": i, "donor": old["donor"], "PDO": line, "drug_ID": ident,
                         "author_AUC": old["source_AUC"], "AUC_cell": f"G{i}", "Max_conc_cell": f"D{i}",
                         "published_max_uM": maximum, "nominal_min_uM_from_primary_protocol": str(dose_grid[0]),
                         "nominal_doses_uM_low_to_high": "|".join(map(str,dose_grid)),
                         "endpoint": "6-day author-reported relative viability AUC", "direction": "larger = greater remaining viability",
                         "shared_nominal_primary_range": 1, "named_plate_run_repeat_ID": "",
                         "verified_link_to_raw_dose_and_control_wells": 0, "blank_identifier_means": "not published in S2b"})
    finally:
        workbook.close()
    assert {r["S2b_excel_row"] for r in rows} == set(by_row) and len(rows) == 60
    independent = csv_rows(R_READBACK)
    assert len(independent) == len(rows)
    assert {(r["PDO"], r["donor"], r["S2b_excel_row"], Decimal(r["author_AUC"])) for r in rows} == {
        (r["organoid"], r["donor"], int(r["source_row"]), Decimal(r["AUC"])) for r in independent}
    assert (parameter_count, len(drug_ids)) == (5016,83)
    grouped = {}
    for row in rows:
        grouped.setdefault((row["donor"], row["PDO"]), []).append(row)
    lines = []
    for (donor, line), records in sorted(grouped.items(), key=lambda kv: (int(kv[0][0][1:]), kv[0][1])):
        lines.append({"donor": donor, "PDO": line, "n_AUC": len(records),
                      "n_shared_nominal_range": sum(r["shared_nominal_primary_range"] for r in records),
                      "n_well_level_verified": sum(r["verified_link_to_raw_dose_and_control_wells"] for r in records),
                      "S2b_rows": "|".join(str(r["S2b_excel_row"]) for r in records)})
    dist = Counter(r["n_AUC"] for r in lines)
    assert dist == {2:6, 3:9, 4:1, 5:1, 6:2} and len(lines) == 19 and len({r["donor"] for r in rows}) == 18
    assert [r["PDO"] for r in lines if r["donor"] == "P19"] == ["P19a","P19b"]
    return rows, lines, dist


def main():
    retrieved = load_json(LOG)
    for name, result in retrieved.items():
        if result["status"] == "verified_public_file":
            assert sha(SRC/name) == result["sha256"]
    relpath = PROJECT / "current_repair_release.json"
    release = load_json(relpath)
    errata = PROJECT / release["active_eligibility_errata"]
    assert load_json(errata)["corrected_target_candidate_studies"] == 11
    assert release["scientific_method_gate"] == "HOLD_FOR_SCIENTIFIC_VALIDATION" and not release["allow_full_scientific_analysis"]
    assert sha(PRIMARY) == load_json(PRIMARY.with_name(PRIMARY.name + ".receipt.json"))["sha256"]
    pub = publication()
    files = publication_inventory()
    val = validation_screen()
    rows, lines, freq = published_endpoints()
    write_rows("utrecht_60_auc.csv", rows)
    write_rows("line_denominators.csv", lines)
    write_rows("validation_runs.csv", val)
    source_read = [PRIMARY, PRIOR_RECORDS, R_READBACK, PRIOR / "增量检验预设方案.md", PRIOR / "资格核对简报.md",
                   PRIOR / "sources/PMC6428276.xml", relpath, errata, PROJECT / release["overview"],
                   PROJECT.parent / ".agents/skills/database-lookup/SKILL.md", 
                   PROJECT.parent / ".agents/skills/database-lookup/references/retrieval-contract.md"]
    links = {}
    for doc in ROOT.glob("*.md"):
        local = []
        for url in re.findall(r"\[[^\]\n]+\]\(([^)\n]+)\)", doc.read_text(encoding="utf-8")):
            if not url.startswith(("https://","http://","#")):
                assert (doc.parent / url.split("#")[0]).exists(), (doc.name, url)
                local.append(url)
        links[doc.name] = len(local)
    result = {"task": "9c847ebddbc74ff9", "release_gate": release["scientific_method_gate"],
              "purpose": "Check the published endpoint; no expression data read, no outcome models fitted.",
              "methods": pub, "publication_archive_filenames_and_bytes": files,
              "mirrors_verified": {"publisher_S2_equals_BioStudies_S2": True,
                                   "publisher_S5_equals_BioStudies_S5_and_S6": True,
                                   "accepted_DOCX_paragraph_101_matches_published_S3": True},
              "verified_source_files": {k:v["sha256"] for k,v in retrieved.items() if v["status"]=="verified_public_file"},
              "published_S2b": {"primary_parameter_rows_all_drugs": 5016, "unique_drugs": 83, "1088_rows": len(rows),
                               "reported_AUC_values": 60, "prior_independent_R_readback_matches": len(rows),
                               "line_count": len(lines), "donors": 18,
                               "normalized_AUC_range": [min(float(r["author_AUC"]) for r in rows),
                                                        max(float(r["author_AUC"]) for r in rows)],
                               "source_row_multiplicity_distribution_lines": dict(sorted(freq.items())),
                               "published_common_design": [60,60], "named_per_row_plate_mapping": [0,60],
                               "same_plate_raw_curve_and_controls_reconstructable": [0,60]},
              "S5_validation_rows_for_1088": [v["irinotecan_1088_rows"] for v in val],
              "original_integration_measure_linear_vs_log": "not explicitly specified for the trapezoids",
              "replay_environment": {"python": sys.version.split()[0], "openpyxl": openpyxl.__version__},
              "source_sha256": {p.as_posix():sha(p) for p in source_read},
              "table_sha256": {p.name:sha(p) for p in sorted(TABLES.glob("*.csv"))}, "verified_local_link_counts": links}
    (ROOT/"checks/verification.json").write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print("60/60 published 1088 AUC values and common nominal primary range; 19 PDOs, 18 donors; 0/60 well-level replays.")


if __name__ == "__main__":
    main()
