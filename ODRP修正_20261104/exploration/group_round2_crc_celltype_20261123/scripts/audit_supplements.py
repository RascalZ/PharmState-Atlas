"""Offline, content-level audit of the Mo et al. publication package, not cell annotation."""
import csv
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import xlrd

import fetch_sources as source


ROOT = source.ROOT
PROJECT = ROOT.parents[1]
FROZEN = ROOT.parent / "r3_crc_irinotecan_celltypes_20261123"
TABLES = ROOT / "tables"
CHECKS = ROOT / "checks"
PDF, XLS = [source.SOURCES / name for name in source.SUPPLEMENTS]
# Additional content check only; grain and field inventories determine whether records are linkable.
BARCODE = re.compile(r"(?<![ACGTN])[ACGTN]{14,18}(?:-\d+)?(?![ACGTN])", re.IGNORECASE)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_table(name, rows):
    with (TABLES / name).open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def source_catalogues():
    bio = json.loads((source.SOURCES / "biostudies.json").read_text(encoding="utf-8"))
    files = {}
    def collect(node):
        if isinstance(node, dict):
            if node.get("type") == "file":
                assert node["path"] not in files
                files[node["path"]] = int(node["size"])
            for value in node.values():
                collect(value)
        elif isinstance(node, list):
            for value in node:
                collect(value)
    collect(bio["section"])
    assert bio["accno"] == "S-EPMC9631073" and files == {p.name: p.stat().st_size for p in (PDF, XLS)}
    proj = (source.SOURCES / "cncb_bioproject.html").read_text(encoding="utf-8")
    sample = (source.SOURCES / "wes_biosample.html").read_text(encoding="utf-8")
    assert all(v in sample for v in ["SAMC2014186", "HRS334712", "HRA001823", "PRJCA007901", "WES", "Controlled Access"])
    sample_ids = set(re.findall(r'["\'][^"\']*biosample/browse/(SAMC\d+)["\']', proj))
    assert len(sample_ids) == 50 and "SAMC2014186" in sample_ids
    assert all(name in proj for name in ["Whole genome sequencing", "Transcriptome or Gene expression", "Raw sequence reads"])
    hra = json.loads((source.SOURCES / "project_gsa.json").read_text(encoding="utf-8"))
    omix = json.loads((source.SOURCES / "project_omix.json").read_text(encoding="utf-8"))
    assert hra["totalCount"] == len(hra["listHras"]) == 1
    entry, = hra["listHras"]
    assert (entry["accession"], entry["prjAccession"], entry["isControlledAccess"], entry["isFilePublic"]) == (
        "HRA001823", "PRJCA007901", 1, 0)
    assert omix["totalCount"] == len(omix["listOmix"]) == 0
    return {"biostudies_file_count": len(files), "biostudies_files": files, "cncb_project_biosample_links": len(sample_ids),
            "gsa_human_linked_record_count": 1, "gsa_human_accession": entry["accession"],
            "gsa_isControlledAccess": entry["isControlledAccess"], "gsa_isFilePublic": entry["isFilePublic"],
            "omix_linked_record_count": 0, "biosample_with_explicit_WES_description": "SAMC2014186"}


def workbook():
    book = xlrd.open_workbook(str(XLS), formatting_info=True)
    assert book.biff_version == 80 and book.sheet_names() == [f"Table S{i}" for i in range(1, 8)]
    sheets = book.sheets()
    assert all(s.visibility == 0 for s in sheets)
    units = [
        ("供者临床与病理", "患者", "A3:Y27", 25, [2]),
        ("CMS 基因集", "基因", "A3:B474", 472, [2]),
        ("bulk CMS 分型", "标本", "A2:D116", 115, [1]),
        ("单细胞测序质控汇总", "PDO 标本（按列）", "B2:E10", 4, [4]),
        ("CMS 分型中心值", "基因 × 20 个中心", "A3:U612", 610, [2]),
        ("三种单药 IC50", "PDO 标本", "A3:D52", 50, [1, 2]),
        ("联合方案与随访", "患者", "A2:F24", 23, [1]),
    ]
    counts = [
        len({x for x in sheets[0].col_values(0) if re.fullmatch(r"P\d+", str(x))}),
        len(set(sheets[1].col_values(0, 2))), len(set(sheets[2].col_values(0, 1))),
        len(set(sheets[3].row_values(3, 1))), len(set(sheets[4].col_values(0, 2))),
        len(set(sheets[5].col_values(0, 2))), len(set(sheets[6].col_values(0, 1))),
    ]
    inventory = []
    for sheet, (meaning, unit, data_range, expected, header_rows), count in zip(sheets, units, counts):
        strings = [cell.value for row in sheet.get_rows() for cell in row if cell.ctype == xlrd.XL_CELL_TEXT]
        header_values = [sheet.row_values(n - 1) for n in header_rows]
        candidates = sum(bool(BARCODE.search(value)) for value in strings)
        assert candidates == 0 and count == expected
        assert not sheet.hyperlink_list and not sheet.cell_note_map
        inventory.append({
            "sheet": sheet.name, "content": meaning, "record_unit": unit, "n_records": count,
            "excel_data_range": data_range, "used_rows": sheet.nrows, "used_columns": sheet.ncols,
            "visible": sheet.visibility == 0, "header_row_numbers": ",".join(map(str, header_rows)),
            "headers_verbatim_json": json.dumps(header_values, ensure_ascii=False),
            "metric_names_if_transposed_json": json.dumps(sheet.col_values(0, 1), ensure_ascii=False) if sheet.name == "Table S4" else "",
            "text_values_examined": len(strings), "14_to_18nt_candidate_strings": candidates,
            "cell_level_annotation_rows": 0,
        })
    assert Counter(sheets[2].col_values(2, 1)) == {"TCGA": 65, "CRC": 25, "LM": 25}
    assert set(sheets[1].col_values(1, 2)) == {"CMS1", "CMS2", "CMS3", "CMS4"}
    assert sheets[4].ncols - 1 == 20
    return inventory, sheets[3]


def sample_accounting(sheet):
    expected_metrics = ["SampleType", "Technology for sequencing", "Sample ID", "Species",
                        "Estimated Number of Cells by CellRanger", "Mean Reads per Cell", "Median Genes per Cell",
                        "Valid Barcodes", "Cells after QC filtering"]
    assert sheet.col_values(0, 1) == expected_metrics
    assert sheet.cell_value(1, 1) == "Organoids" and sheet.cell_value(2, 1) == "scRNA-seq"
    rows = []
    for col in range(1, sheet.ncols):
        sample_id = sheet.cell_value(3, col)
        match = re.fullmatch(r"(P3|P13)_(CRC|LM) organoid", sample_id)
        assert match and sheet.cell_value(4, col) == "Human"
        donor, lesion = match.groups()
        cr = int(sheet.cell_value(5, col))
        post_qc = int(sheet.cell_value(9, col))
        fraction = sheet.cell_value(8, col)
        letter = xlrd.colname(col)
        rows.append({"donor": donor, "sample_ID": sample_id, "species": "Homo sapiens",
                     "lesion_origin": {"CRC": "结直肠原发灶", "LM": "肝转移灶"}[lesion], "assayed_material": "PDO",
                     "assay": "scRNA-seq (whole cells)", "CellRanger_estimated_cells": cr,
                     "mean_reads_per_cell": int(sheet.cell_value(6, col)),
                     "median_genes_per_cell": int(sheet.cell_value(7, col)),
                     "Valid_Barcodes_fraction_as_stored": fraction,
                     "Valid_Barcodes_as_formatted": f"{fraction:.2%}", "post_QC_cells": post_qc,
                     "CellRanger_minus_post_QC": cr - post_qc,
                     "recoverable_cell_keys_with_author_lineage": 0,
                     "cell_specific_QC_or_doublet_membership": "未公布",
                     "number_author_unclassified": "未知", "physical_library_ID_for_native_barcode": "未核实",
                     "source_sheet_column": f"Table S4!{letter}4:{letter}10"})
    assert len({r["sample_ID"] for r in rows}) == 4 and len({r["donor"] for r in rows}) == 2
    assert [r["post_QC_cells"] for r in rows] == [20331, 10974, 11882, 9801]
    return rows


def paper_context(post_qc):
    article = ET.parse(source.AUTHORS_XML)
    ids = {n.get("pub-id-type"): n.text for n in article.findall(".//article-meta/article-id")}
    assert ids["doi"] == "10.1002/advs.202204097" and ids["pmid"] == "36058001"
    authors = article.findall(".//article-meta/contrib-group/contrib/name")
    first = [n.findtext("given-names") + " " + n.findtext("surname") for n in authors[:3]]
    assert first == ["Shaobo Mo", "Peiyuan Tang", "Wenqin Luo"]
    sections = {sec.findtext("title", default=""): sec for sec in article.findall(".//sec")}
    def section(title):
        s = sections[title]
        return s.get("id"), " ".join("".join(s.itertext()).split())
    results_id, result = section("Single Cell RNA Sequencing Profiling in CRLM Organoids")
    methods_id, methods = section("Single‐Cell RNA Sequencing (scRNA‐Seq) Analysis")
    data_id, statement = section("Data Availability Statement")
    assert all(x in result for x in [str(post_qc), "doublet removal", "cluster 1, 2, 3, 4, 5, 6", "cell cycle markers",
                                    "cluster 0, 7, 8, 9", "Goblet cells"])
    assert all(v in methods for v in ["GRCH38", "4.0.0", "> 500", "<15%", "CMSclassifier"])
    assert "corresponding author upon reasonable request" in statement
    return {"first_authors": first, "doi": ids["doi"], "pmid": ids["pmid"], "result_jats_id": results_id,
            "method_jats_id": methods_id, "data_statement_jats_id": data_id,
            "published_post_QC_cells_equals_S4": post_qc, "clusters_stem_TA_and_cycle": [1,2,3,4,5,6],
            "clusters_mature_like": [0,7,8,9], "reported_cluster_to_lineage_mappings": 10,
            "whole_cell_QC": {"detected_genes": ">500", "mitochondrial_fraction": "<0.15",
                              "doublets": "removal reported; no cell-specific disposition in the supplements"}}


def poppler(name):
    installed = Path("C:/poppler/Library/bin") / (name + ".exe")
    if installed.is_file():
        return str(installed)
    result = shutil.which(name)
    if not result:
        raise RuntimeError(f"{name} is required for the supplemental PDF check.")
    return result


def pdf_evidence():
    text = subprocess.check_output([poppler("pdftotext"), "-layout", "-enc", "UTF-8", str(PDF), "-"])
    pages = text.decode("utf-8").split("\f")
    if not pages[-1].strip():
        pages.pop()
    assert len(pages) == 28 and "reasonable request" in pages[6]
    assert "Figure S7" in pages[19] and "Ki67" in pages[19]
    assert "Figure   S8" in pages[20] or "Figure S8" in " ".join(pages[20].split())
    assert "Figure S9" in pages[21] and "CMS signatures" in pages[21] and "velocities" in pages[21]
    attached = subprocess.check_output([poppler("pdfdetach"), "-list", str(PDF)]).decode("utf-8").strip()
    assert attached == "0 embedded files"
    return {"pages": len(pages), "embedded_files": 0, "data_statement_page": 7, "figures_S7_S8_S9_pages": [20,21,22]}


def previous_results():
    geo = source.PREV / "evidence" / "GSE261012_family.soft.gz"
    with gzip.open(geo, "rt", encoding="utf-8") as f:
        lines = f.read().splitlines()
    titles = [line.split(" = ", 1)[1] for line in lines if line.startswith("!Sample_title = ")]
    files = [line for line in lines if line.startswith("!Series_supplementary_file = ")]
    assert len(titles) == 12 and {s.split(",")[0] for s in titles} == {"P18"}
    assert len(files) == 3 and all(s.endswith(".tar.gz") for s in files)
    summary = json.loads((source.PREV / "checks/verification.json").read_text(encoding="utf-8"))
    assert summary["current_type_qualified_rows"] == 2
    assert summary["planned_donor_condition_method_rows"] == 36 and summary["current_composition_eligible_rows"] == 0
    assert summary["current_same_type_paired_donors_by_method"] == {"ucell_signed": 0, "bcs": 0}
    with (source.PREV / "tables/P006_frozen_replay.csv").open(encoding="utf-8-sig", newline="") as f:
        p006 = list(csv.DictReader(f))
    assert len(p006) == 2 and {r["method"] for r in p006} == {"ucell_signed", "bcs"}
    assert all((r["donor"], r["tissue"], r["lineage"]) == ("P006", "normal", "absorptive") for r in p006)
    return {"GSE261012": {"GSM_count": 12, "donors": ["P18"], "count_archives_listed": 3, "downloaded_count_archives": 0},
            "target_prior_results": {"composition": [0,36], "paired_each_method": [0,9],
                                     "retained_exploratory_normal_donor": "P006"}}


def figure_marker_check():
    manifest = json.loads((FROZEN / "reference_protocol.json").read_text(encoding="utf-8"))
    files = {}
    for entry in manifest["frozen_inputs"]:
        path = PROJECT.parent / entry["path"]
        if path.name in ("proposed_program_gene_sets.json", "seurat_2019_cycle.txt"):
            assert sha(path) == entry["sha256"]
            files[path.name] = path
    programs = json.loads(files["proposed_program_gene_sets.json"].read_text(encoding="utf-8"))["cycle_program"]
    full = set(programs["common_raw4"])
    reduced = set(programs["common_raw4_remove_all11"])
    phase = set(files["seurat_2019_cycle.txt"].read_text(encoding="utf-8-sig").split())
    assert len(full) == 312 and len(reduced) == 164 and reduced < full
    # Transcribed from the two ticks over the 'Cell cycle' bracket in published Figure 4B.
    markers = ["MKI67", "PCNA"]
    assert all(g in full and g in phase and g not in reduced for g in markers)
    return ({"figure": "4B", "figure_bracket": "Cell cycle", "visually_transcribed_markers": markers,
             "in_312_gene_set": markers, "in_164_gene_set": [], "in_reference_phase_exclusions": markers},
            list(files.values()))


def main():
    receipt = json.loads(source.LOG.read_text(encoding="utf-8"))
    source.verify(receipt)
    primary_sources = source_catalogues()
    inventory, qc_sheet = workbook()
    rows = sample_accounting(qc_sheet)
    post_qc = sum(r["post_QC_cells"] for r in rows)
    before_qc = sum(r["CellRanger_estimated_cells"] for r in rows)
    paper = paper_context(post_qc)
    pdf = pdf_evidence()
    previous = previous_results()
    marker_check, marker_files = figure_marker_check()
    assert post_qc == 52988 and before_qc == 58369
    release = PROJECT / "current_repair_release.json"
    data_release = json.loads(release.read_text(encoding="utf-8-sig"))
    assert data_release["allowed_use"] == "algorithm_and_data_chain_diagnostics_only"
    assert data_release["scientific_method_gate"] == "HOLD_FOR_SCIENTIFIC_VALIDATION"
    inputs = [source.AUTHORS_XML, source.ARCHIVE_LIST, source.PREV / "checks/verification.json",
              source.PREV / "evidence/GSE261012_family.soft.gz", source.PREV / "tables/P006_frozen_replay.csv",
              FROZEN / "protocol.json", FROZEN / "reference_protocol.json", release,
              PROJECT / data_release["active_eligibility_errata"], *marker_files]
    skill_dir = PROJECT.parent / ".agents/skills/database-lookup"
    inputs += [skill_dir / "SKILL.md", skill_dir / "references/retrieval-contract.md", skill_dir / "references/geo.md"]
    write_table("workbook_inventory.csv", inventory)
    write_table("S4_specimens_and_keys.csv", rows)
    eligibility = [
        ("出版附件实读", "文件", 2, 2, "JATS、PMC 目录和 BioStudies 的两个附名一致"),
        ("可确定供者和病灶来源的单细胞 PDO", "PDO 标本", 4, 4, "S4 四列均为 Human、organoid"),
        ("可核实的簇到宽类映射", "簇", 10, 10, "正文 2.5 给出两类归并，干/TA 样含周期标志"),
        ("可连原生键、标本及作者谱系", "出版研究质控后细胞", sum(r["recoverable_cell_keys_with_author_lineage"] for r in rows),
         post_qc, "七表逐张检查，S4 是文库统计，图点无原生键"),
        ("有可连键逐细胞谱系的 PDO", "PDO 标本", 0, 4, "四列均无对应的逐细胞注释记录"),
        ("具备可核验独立谱系真值的候选供者", "候选单细胞供者", 0, 2, "逐细胞键和周期独立性门槛未同时满足"),
    ]
    write_table("reference_eligibility.csv", [dict(zip(("condition","unit","numerator","denominator","evidence"), e)) for e in eligibility])
    links = []
    for doc in sorted(ROOT.glob("*.md")):
        for url in re.findall(r"\[[^\]\n]+\]\(([^)\n]+)\)", doc.read_text(encoding="utf-8")):
            if url.startswith(("https://", "http://", "#")):
                continue
            local = (doc.parent / url.split("#")[0]).resolve()
            assert local.exists(), (doc.name, url)
            links.append({"doc": doc.name, "path": url})
    summary = {"pmc": source.VERSION, "archive": primary_sources, "article": paper, "supplement_pdf": pdf,
               "biff_version": 80, "worksheets": len(inventory), "hidden_worksheets": 0,
               "estimated_before_filtering": before_qc, "total_after_filtering": post_qc,
               "difference_of_S4_totals": before_qc - post_qc, "qualified_cell_rows": 0, "qualified_PDOs": [0,4],
               "qualified_reference_donors": [0,2], "unclassified_count": None,
               "holdout_validation": "not estimable", "target_linking_or_new_effects_run": False,
               "cycle_marker_check": marker_check,
               **previous, "software": {"python": sys.version.split()[0], "xlrd": xlrd.__version__},
               "inputs_sha256": {p.as_posix(): sha(p) for p in inputs},
               "table_sha256": {p.name: sha(p) for p in TABLES.glob("*.csv")}, "local_links_checked": links}
    (CHECKS / "audit.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("Checked 2 supplements, 7 sheets, 4 PDOs, 52988 post-QC cells, 0 complete key-and-lineage records.")


if __name__ == "__main__":
    main()
