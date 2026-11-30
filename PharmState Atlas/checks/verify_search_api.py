"""Compare the local advanced search and CSV exports with the frozen manuscript sources."""
import csv
import hashlib
import io
import json
import math
import re
from collections import Counter
from pathlib import Path
from urllib.parse import parse_qs, urlencode, urlparse
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
BASE = "http://127.0.0.1:4177"


def read(path, params=None):
    url = BASE + path + ("?" + urlencode(params) if params else "")
    with urlopen(url, timeout=12) as response:
        return response.read()


def load_page(**params):
    return json.loads(read("/api/search", params))


def collect(**params):
    first = load_page(**params, page=1)
    items = list(first["items"])
    size = first["pageSize"]
    for page in range(2, math.ceil(first["total"] / size) + 1):
        result = load_page(**params, page=page)
        assert (result["total"], result["page"], result["pageSize"]) == (first["total"], page, size)
        assert result["facets"] == first["facets"] and result["releaseId"] == first["releaseId"]
        items.extend(result["items"])
    assert len(items) == first["total"] == len({row["id"] for row in items}), "Duplicate or missing page results"
    return first, items


def csv_rows(blob):
    return list(csv.DictReader(io.StringIO(blob.decode("utf-8-sig"), newline="")))


def near(actual, raw, scale=1):
    # Figure display values retain six significant digits; source downloads retain full precision.
    assert math.isclose(float(actual), float(raw) * scale, rel_tol=5.1e-6), (actual, raw)


def quantity(raw):
    return str(int(float(raw))) if raw else "—"


def check_measures(key, raw, item):
    expected = {
        "1A": [("Donor-level cell-cycle RNA difference", "mean log1p(CP10k)", "effect164")],
        "1B": [("Donor-weighted cell-cycle RNA difference", "mean log1p(CP10k)", "plotted_value")],
        "1C": [("Same-nucleus cell-cycle RNA difference", "mean log1p(CP10k)", "same_RNA_M2"),
               ("Same-nucleus E2F-like motif accessibility difference", "chromVAR Z", "same_ATAC_Z_M2")],
        "2": [("Joint-low fraction in high group", "%", "S_fraction"), ("Joint-low fraction in low group", "%", "R_fraction"),
              ("Joint-low fraction, high minus low", "percentage points", "difference_pp")],
        "krieger-scores": [("Median UCell score", "score", "ucell_signed"), ("Median Beyondcell score", "score", "bcs")],
        "krieger-response": [("72-hour proliferation-inhibition AUC", "AUC", "proliferation_inhibition_AUC"),
                             ("72-hour cell-death AUC", "AUC", "death_AUC"),
                             ("LD50 lower bound (right-censored)" if raw.get("LD50_right_censored") == "True" else "LD50",
                              "nM", "LD50_nM_value_or_lower_bound")],
        "utrecht-response": [("Six-day viability AUC", "AUC", "published_AUC")],
    }[key]
    actual = {(m["name"], m["unit"]): m["value"] for m in item["measures"]}
    assert actual.keys() == {(name, unit) for name, unit, _ in expected}
    for name, unit, col in expected:
        if raw[col] == "":
            assert actual[name, unit] is None
        else:
            value = float(raw[col]) * (100 if unit == "%" else 1)
            assert math.isclose(actual[name, unit], value, rel_tol=1e-14), (item["id"], col, value)


def check_figure(panel, raw, item, detail):
    expected_type = {"1A": "cycle-rna", "1C": "rna-atac", "2": "joint-low"}.get(panel)
    if panel == "1B":
        real = raw["kind"] == "real"
        expected_type = "signature-reference" if real else "matched-control"
    assert item["type"] == expected_type
    drug = "oxaliplatin" if panel == "2" else "irinotecan"
    assert item["drug"] == drug and item["signature"] == ("sig-21426" if panel == "2" else "sig-20898")
    dataset = raw.get("dataset_id", "GSE294559")
    slug = "krieger" if dataset == "Krieger2021_PDAC" else dataset.lower()
    assert item["studySlug"] == slug
    url = urlparse(item["pointUrl"])
    query = parse_qs(url.query)
    assert url.path == "/search/" + drug
    assert (query["panel"], query["point"], query["study"]) == ([panel], [str(item["sourceRow"])], [slug])
    value = item["result"]
    denom = item["denominator"]
    status = "evaluable"
    if panel != "1B":
        donor = raw.get("donor") or raw["donor_id"].split("::")[-1]
        assert item["donor"] == item["subject"] == donor
    if panel in ("1A", "1B"):
        number = raw["effect164" if panel == "1A" else "plotted_value"]
        if number:
            near(value.split()[0], number)
            assert "log1p(CP10k)" in value
        else:
            assert value == "—"
        if raw["plotted"] == "no":
            status = "unmatched" if panel == "1B" else "held"
    if panel == "1A":
        assert denom.endswith(quantity(raw["S"]) + " / " + quantity(raw["R"]))
        assert detail["Eligible / registered culture units"] == raw["n_fit_units"] + " / " + raw["n_registered_units"]
    elif panel == "1B":
        assert item["donor"] is None and ("Observed signature" in item["subject"] if real else raw["set_id"] in item["subject"])
        assert denom == quantity(raw["n_paired_donors"]) + " donors · " + quantity(raw["n_paired_units"]) + " culture units"
        prefix = "real" if real else "control"
        group_sizes = next(v for k, v in detail.items() if k.startswith("High / low groups"))
        assert group_sizes == quantity(raw[prefix + "_S"]) + " / " + quantity(raw[prefix + "_R"])
    elif panel == "1C":
        near(re.search(r"RNA (\S+)", value)[1], raw["same_RNA_M2"])
        near(re.search(r"ATAC (\S+)", value)[1], raw["same_ATAC_Z_M2"])
        assert "log1p(CP10k)" in value and "chromVAR Z" in value
        assert denom.endswith(raw["S"] + " / " + raw["R"])
    else:
        method = "UCell" if raw["method"] == "ucell_signed" else "Beyondcell"
        assert query["method"] == [method] and item["method"] == method
        if raw["status"] == "ESTIMABLE_ACTUAL":
            high, low = re.findall(r"([-\d.eE+]+)%", value)
            near(high, raw["S_fraction"], 100)
            near(low, raw["R_fraction"], 100)
            for group in ("S", "R"):
                assert quantity(raw["events_" + group]) + "/" + quantity(raw["n_" + group]) in denom
            if raw["model_status"] == "HOLD_conditional":
                status = "conditional"
        else:
            status = "held"
            assert value == "—" and denom.endswith(quantity(raw["candidate_n_S"]) + " / " + quantity(raw["candidate_n_R"]))
    assert item["status"] == status
    if status in ("held", "unmatched"):
        assert query["view"] == ["table"]


def check_supplement(key, raw, item, detail, signatures):
    assert item["pointUrl"] is None
    if key == "utrecht-response":
        assert (item["studySlug"], item["drug"], item["subject"], item["donor"]) == (
            "gse64392", "irinotecan", raw["pdo"], raw["donor"])
        assert item["result"].endswith(" " + raw["published_AUC"])
        assert detail["GEO sample"] == raw["gsm"] and detail["Exposure duration"] == raw["days"] + " days"
        assert detail["Original source"] == "Table S2b, row " + raw["s2b_row"] + ", drug ID " + raw["drug_id"]
    else:
        assert (item["studySlug"], item["drug"], item["donor"]) == ("krieger", raw["drug"], raw["pdo_id"])
    if key == "krieger-scores":
        signature = signatures[raw["signature_id"]]
        assert item["type"] == "signature-score" and item["signature"] == signature["signature_id"]
        assert detail["Median UCell score"] == raw["ucell_signed"] and detail["Median Beyondcell score"] == raw["bcs"]
        assert item["denominator"].startswith(raw["n_eligible"] + " / " + raw["n_cells"] + " ")
        assert detail["Signature source"] == raw["study"] + " · " + raw["signature_id"]
        assert detail["Source identifier"] == str(signature["original_id"])
    else:
        assert item["type"] == "drug-response" and item["status"] == "measured" and item["signature"] is None
    if key == "krieger-response":
        assert detail["Proliferation-inhibition AUC"] == raw["proliferation_inhibition_AUC"] and detail["Cell-death AUC"] == raw["death_AUC"]
        ld50 = detail["LD50 (nM)"]
        assert ld50.split(" (")[0] == raw["LD50_nM_source"]
        assert ("right-censored" in ld50) == (raw["LD50_right_censored"] == "True")
        assert detail["Original source"] == raw["source_table"] + " · PDF page " + raw["source_pdf_page"] 
        assert detail["Exposure duration"] == raw["exposure_hours"] + " hours"


def check_sources(items, signatures):
    by_key = {(item["sourceFile"], item["sourceRow"]): item for item in items}
    assert len(by_key) == len(items)
    checked = set()
    for folder in ("figures", "evidence"):
        directory = ROOT / folder
        manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
        for key, entry in manifest["sources"].items():
            if key == "signature-definitions":
                continue
            filename = Path(entry["source_path"]).name
            blob = (directory / "sources" / filename).read_bytes()
            assert hashlib.sha256(blob).hexdigest() == entry["sha256"]
            rows = csv_rows(blob)
            assert len(rows) == entry["row_count"]
            for source_row, raw in enumerate(rows, 2):
                item = by_key[(filename, source_row)]
                detail = {v["label"]: v["value"] for v in item["details"]}
                if folder == "figures":
                    check_figure(key, raw, item, detail)
                else:
                    check_supplement(key, raw, item, detail, signatures)
                check_measures(key, raw, item)
                if source_row == 2:
                    if folder == "figures":
                        assert read(item["originalSourceUrl"]) == blob
                        assert read(item["sourceUrl"]) == (directory / "english" / filename).read_bytes()
                    else:
                        assert read(item["sourceUrl"]) == blob
                checked.add(item["id"])
            print(f"{filename}: verified {len(rows)} records and full source download")
    assert checked == {row["id"] for row in items}


def check_queries(page, items, signatures):
    assert page["inventory"] == {"records": len(items), "studies": len({r["studySlug"] for r in items}),
                                 "drugs": len({r["drug"] for r in items})}
    counts = Counter(r["type"] for r in items)
    assert len(counts) == 7 and counts == {f["value"]: f["count"] for f in page["facets"]["type"]}
    scores = [r for r in items if r["type"] == "signature-score"]
    assert len({r["donor"] for r in scores}) == 12
    utrecht = [r for r in items if r["type"] == "drug-response" and r["studySlug"] == "gse64392"]
    assert len({r["subject"] for r in utrecht}) == 19 and len({r["donor"] for r in utrecht}) == 18
    donors = Counter(r["studySlug"] + "::" + r["donor"] for r in items if r["donor"])
    assert donors == {f["value"]: f["count"] for f in page["facets"]["donor"]}
    gene_directions = {}
    for sid, definition in signatures.items():
        for arm in ("up", "down"):
            for gene in definition[arm]:
                gene_directions.setdefault(gene, {})[sid] = arm
    assert len(gene_directions) == 4398
    cross_signed = next(g for g, matches in gene_directions.items() if set(matches.values()) == {"up", "down"})
    single = next(g for g, matches in gene_directions.items() if len(matches) == 1)
    for gene in (single, cross_signed):
        _, found = collect(gene=gene.lower(), pageSize=7)
        selected = gene_directions[gene]
        assert {r["id"] for r in found} == {r["id"] for r in scores if r["signature"] in selected}
        assert all(r["matchedGene"] == {"symbol": gene.upper(), "direction": selected[r["signature"]]} for r in found)
    assert load_page(gene=single + "_NO_EXACT_GENE")["total"] == 0
    combined = {"study": "krieger", "drug": "irinotecan", "type": "signature-score", "donor": "krieger::p003",
                "signature": "sig-20898", "method": "UCell"}
    _, result = collect(**combined, pageSize=1)
    assert [r["id"] for r in result] == [r["id"] for r in scores if r["donor"] == "p003" and r["signature"] == "sig-20898"]
    assert load_page(study="gse64392", donor="krieger::p003")["total"] == 0
    source_counts = Counter(signatures[r["signature"]]["study"] for r in items if r["signature"])
    assert source_counts == {f["value"]: f["count"] for f in page["facets"]["source"]}
    assert {f["value"]: f["count"] for f in page["facets"]["state"]} == {
        "cycle": counts["rna-atac"] + counts["cycle-rna"] + counts["matched-control"] + counts["signature-reference"],
        "e2f-accessibility": counts["rna-atac"], "joint-low": counts["joint-low"],
    }
    _, atac = collect(state="e2f-accessibility", source="GDSC", study="gse294559", pageSize=2)
    assert {r["id"] for r in atac} == {r["id"] for r in items if r["type"] == "rna-atac"}
    assert load_page(state="e2f-accessibility", source="PRISM")["total"] == 0
    _, prism = collect(source="PRISM", type="signature-score", pageSize=10)
    assert {r["id"] for r in prism} == {r["id"] for r in scores if signatures[r["signature"]]["study"] == "PRISM"}
    assert [r["id"] for r in collect(pageSize=31)[1]] == [r["id"] for r in items]
    print(f"{len(counts)} evidence types; {len(gene_directions)} source gene symbols; pagination, filters and study-scoped donors verified")
    return cross_signed


def check_export(items, gene, release):
    all_numbers = {m["name"] + " [" + m["unit"] + "]" for item in items for m in item["measures"]}
    stable_headers = None
    for params in ({}, {"gene": gene}, {"study": "krieger", "type": "drug-response"},
                   {"study": "gse64392", "type": "matched-control"}):
        expected = collect(**params, pageSize=100)[1] if params else items
        blob = read("/api/search.csv", {**params, "page": 3, "pageSize": 1})
        assert blob.startswith(b"\xef\xbb\xbf")
        reader = csv.DictReader(io.StringIO(blob.decode("utf-8-sig"), newline=""))
        rows = list(reader)
        if stable_headers is None:
            stable_headers = reader.fieldnames
        assert stable_headers == reader.fieldnames and all_numbers.issubset(stable_headers)
        assert [row["record_id"] for row in rows] == [item["id"] for item in expected]
        for row, item in zip(rows, expected):
            assert row["source_row"] == str(item["sourceRow"]) and row["source_download"] == item["sourceUrl"]
            assert row["source_file"] == item["sourceFile"] and row["release"] == release
            assert row["donor"] == (item["donor"] or "") and row["denominator"] == item["denominator"]
            assert json.loads(row["details_json"]) == item["details"]
            matched = item.get("matchedGene", {})
            assert (row["matched_gene"], row["signature_gene_direction"]) == (
                matched.get("symbol", ""), matched.get("direction", ""))
            numbers = {m["name"] + " [" + m["unit"] + "]": m["value"] for m in item["measures"]}
            for key in all_numbers:
                if numbers.get(key) is None:
                    assert row[key] == "", (item["id"], key)
                else:
                    assert float(row[key]) == numbers[key], (item["id"], key, row[key])
    print("All 747 export rows and their typed measure columns checked; filtered and empty exports ignore pagination")


def check_sorted_results():
    cohort = {"study": "gse64392", "type": "drug-response"}
    for direction in ("asc", "desc"):
        criteria = {**cohort, "sort": "sourceRow", "order": direction}
        _, records = collect(**criteria, pageSize=7)
        positions = [r["sourceRow"] for r in records]
        assert positions == sorted(positions, reverse=direction == "desc")
        exported = csv_rows(read("/api/search.csv", {**criteria, "page": 2, "pageSize": 7}))
        assert [r["id"] for r in records] == [r["record_id"] for r in exported]
    print("Global ordering verified across every page and the complete filtered CSV")


def check_tumor_sites(items):
    groups = {
        "pancreas": {"krieger", "gse297148", "gse296813"},
        "colorectum": {"gse120065", "gse294559", "gse64392"},
        "brain": {"gse173278", "gse141946", "gse185214"},
        "ovary": {"gse202263"},
        "pancreatobiliary": {"gse214295"},
    }
    catalog = json.loads(read("/api/catalog"))["studies"]
    summaries = {entry["id"]: entry for entry in json.loads(read("/api/atlas"))["tissues"]}
    assert set(summaries) == set(groups)
    facets = {f["value"]: f["count"] for f in load_page()["facets"]["tissue"]}
    for tissue, slugs in groups.items():
        assert slugs == {s["slug"] for s in catalog if s["tissue"]["id"] == tissue}
        expected = [i for i in items if i["studySlug"] in slugs]
        measured = [i for i in expected if i["type"] == "drug-response" and i["status"] == "measured"]
        summary = summaries[tissue]
        assert (summary["registeredStudies"], summary["records"], summary["measuredStudies"], summary["measuredRecords"]) == (
            len(slugs), len(expected), len({i["studySlug"] for i in measured}), len(measured))
        assert facets[tissue] == len(expected)
        assert [r["id"] for r in collect(tissue=tissue, pageSize=100)[1]] == [r["id"] for r in expected]
        assert load_page(tissue=tissue, type="drug-response")["total"] == len(measured)
        exported = csv_rows(read("/api/search.csv", {"tissue": tissue}))
        assert [r["record_id"] for r in exported] == [r["id"] for r in expected]
        assert all(r["registered_tumor_site"] == summary["label"] for r in exported)
    assert load_page(tissue="pancreas", study="gse214295")["total"] == 0
    print("Five tumor-site groups verified against registered studies, measured response rows and full CSV exports")


def main():
    sig_path = ROOT / "evidence/sources/signatures.json"
    signature_bytes = sig_path.read_bytes()
    assert read("/api/evidence-sources/signature-definitions.json") == signature_bytes
    definitions = json.loads(signature_bytes)
    signatures = {r["signature_id"]: r for r in definitions}
    assert len(signatures) == 11
    page, items = collect(pageSize=100)
    assert page["total"] == 747 and page["releaseId"] == "r1-table1-20261124-s6"
    check_sources(items, signatures)
    gene = check_queries(page, items, signatures)
    check_export(items, gene, page["releaseId"])
    check_sorted_results()
    check_tumor_sites(items)


if __name__ == "__main__":
    main()
