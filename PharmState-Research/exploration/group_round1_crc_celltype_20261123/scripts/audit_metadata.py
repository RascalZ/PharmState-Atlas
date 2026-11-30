"""Reconcile native GEX keys and document independent public reference labels."""

import csv
import gzip
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

import h5py

OUT = Path(__file__).resolve().parents[1]
OLD = OUT.parent / "r3_crc_irinotecan_celltypes_20261123"
TABLES = OUT / "tables"
CHECKS = OUT / "checks"
EVIDENCE = OUT / "evidence"
NATIVE = re.compile(r"^[ACGT]{16}-1$")


def stream_rows(path, delimiter=","):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter=delimiter)


def save_csv(name, rows):
    with (TABLES / name).open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def check_namespaces():
    units = {row["unit_id"]: row for row in stream_rows(OLD / "inputs/units.csv")}
    native = {row["unit_id"]: row for row in stream_rows(OLD / "tables/native_axes.csv")}
    bare_counts = Counter()
    ledger_keys = set()
    by_unit = Counter()
    p006_ledgers = {}
    for row in stream_rows(OLD / "support/nucleus_labels.csv.gz"):
        unit = units[row["unit_id"]]
        barcode = row["native_barcode"]
        assert NATIVE.fullmatch(barcode)
        assert all(unit[key] == row[key] for key in ("gsm", "library", "donor", "tissue"))
        canonical = f"{unit['gsm']}::{unit['library']}::{barcode}"
        assert canonical == row["cell_id"] and canonical not in ledger_keys
        ledger_keys.add(canonical)
        bare_counts[barcode] += 1
        by_unit[row["unit_id"]] += 1
        if unit["donor"] == "P006":
            cohort = p006_ledgers.setdefault(row["unit_id"], [])
            assert int(row["row_index"]) == len(cohort) + 1
            cohort.append(barcode)
    assert len(ledger_keys) == 83152 and len(units) == 18
    assert {key: int(row["n_native"]) for key, row in native.items()} == by_unit
    h5_checks = []
    for key, ledger in p006_ledgers.items():
        u = units[key]
        path = (OLD / u["raw_path"]).resolve()
        with h5py.File(path, "r") as matrix:
            barcodes = [value.decode("ascii") for value in matrix["matrix/barcodes"][:]]
            fields = list(matrix["matrix"])
            assert barcodes == ledger
            assert not any(re.search(r"annot|label|cluster|qc", name, re.I) for name in fields)
        h5_checks.append({
            "donor": u["donor"], "material": u["tissue"], "GEX_GSM": u["gsm"],
            "author_library": u["library"], "H5": str(path),
            "exact_ordered_matches": len(barcodes), "n_matrix_barcodes": len(barcodes),
            "n_conflicting_keys": 0, "h5_direct_fields": "|".join(fields),
            "author_cell_type_field": "not_available",
            "author_postprocessing_QC": "unobserved",
        })
    assert sorted(row["n_matrix_barcodes"] for row in h5_checks) == [3603, 3854]
    save_csv("P006_native_GEX_axis_checks.csv", h5_checks)
    return {
        "target_libraries": len(units), "fully_namespaced_unique_nuclei": len(ledger_keys),
        "distinct_bare_barcodes": len(bare_counts),
        "bare_sequences_appearing_in_multiple_target_libraries": sum(n > 1 for n in bare_counts.values()),
        "target_nuclei_with_a_cross_library_bare_barcode_collision": sum(n for n in bare_counts.values() if n > 1),
        "max_libraries_per_bare_barcode": max(bare_counts.values()),
        "P006_direct_H5_barcodes": {row["material"]: row["n_matrix_barcodes"] for row in h5_checks},
    }


def new_tissue_label_tables():
    # The labels and specimen/donor descriptions are author tables from separate series.
    # Only source-internal IDs are joined. No independent-reference ID is a target nucleus ID.
    cl_file = EVIDENCE / "GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz"
    meta_file = EVIDENCE / "GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz"
    lee_file = EVIDENCE / "GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz"
    epithelial = {}
    cluster_n = 0
    for row in stream_rows(cl_file):
        cluster_n += 1
        if row["clTopLevel"] == "Epi":
            key = row["sampleID"]
            assert key not in epithelial
            epithelial[key] = row["cl295v11SubFull"]
    by_donor = Counter()
    seen_pelka_donors = set()
    seen_pelka_keys = set()
    pelka_epi_matched = 0
    pelka_meta_n = 0
    for row in stream_rows(meta_file):
        pelka_meta_n += 1
        key = row["cellID"]
        assert key not in seen_pelka_keys
        seen_pelka_keys.add(key)
        donor = row["PID"]
        if donor:
            seen_pelka_donors.add(donor)
        if key in epithelial:
            pelka_epi_matched += 1
            by_donor["GSE178341", donor, row["SPECIMEN_TYPE"], epithelial[key]] += 1
    assert pelka_meta_n == cluster_n and pelka_epi_matched == len(epithelial)

    seen_lee_keys = set()
    lee_donors = set()
    lee_epi = 0
    for row in stream_rows(lee_file, delimiter="\t"):
        key = row["Index"]
        assert key not in seen_lee_keys
        seen_lee_keys.add(key)
        lee_donors.add(row["Patient"])
        if row["Cell_type"] == "Epithelial cells":
            lee_epi += 1
            by_donor["GSE132465", row["Patient"], row["Class"], row["Cell_subtype"]] += 1
    assert len(seen_lee_keys) == 63689 and len(lee_donors) == 23 and lee_epi == 18539

    rows = [
        {"accession": gse, "source_donor": donor, "source_specimen_code": source,
         "published_epithelial_subtype_or_state": label or "missing", "n_cells": number}
        for (gse, donor, source, label), number in sorted(by_donor.items())
    ]
    save_csv("independent_tissue_epithelial_labels_by_donor.csv", rows)
    summaries = []
    for (gse, specimen) in sorted({(r["accession"], r["source_specimen_code"]) for r in rows}):
        subset = [r for r in rows if r["accession"] == gse and r["source_specimen_code"] == specimen]
        classes = sorted({r["published_epithelial_subtype_or_state"] for r in subset})
        summaries.append({
            "accession": gse, "source_specimen_code": specimen,
            "material": "primary tissue or adjacent tissue; see author specimen code",
            "n_source_donors_with_epithelial_annotation": len({r["source_donor"] for r in subset}),
            "n_epithelial_annotations": sum(r["n_cells"] for r in subset),
            "n_distinct_epithelial_label_strings": len(classes),
            "label_strings": "|".join(classes),
            "target_GEX_library_map": "not_applicable_independent_tissue",
            "qualification": "context_only_no_matched_PDO_or_PDO_truth_validation",
        })
    save_csv("independent_tissue_epithelial_label_summary.csv", summaries)
    return {
        "GSE178341": {"author_cluster_rows": cluster_n, "author_metadata_rows": pelka_meta_n,
                      "epi_rows_exact_key_joined": pelka_epi_matched,
                      "unique_source_PIDs_in_metadata": len(seen_pelka_donors)},
        "GSE132465": {"author_annotation_rows": len(seen_lee_keys), "author_patients": len(lee_donors),
                      "epi_rows": lee_epi},
    }


def verify_delivery():
    capacity = list(stream_rows(TABLES / "donor_tail_capacity.csv"))
    replay = list(stream_rows(TABLES / "normal_ref_depth_replay.csv"))
    planned = list(stream_rows(TABLES / "all_planned_type_positions.csv"))
    p006 = list(stream_rows(TABLES / "P006_frozen_replay.csv"))
    assert len(capacity) == 36 and len(planned) == 90
    assert all(row["n_matched_author_label"] == "0" for row in capacity)
    assert all(not row["n_explicit_author_unclassified"] and not row["n_author_final_QC_pass"] for row in capacity)
    current = [row for row in capacity if int(row["current_qualified_types"])]
    assert [(row["donor"], row["tissue"], row["current_qualified_types"]) for row in current] == [
        ("P006", "normal", "1"), ("P006", "normal", "1"),
    ]
    assert (
        Counter(row["first_block"] for row in replay)
        == {"before_type_depth_tail_lt100": 51, "after_type_depth_tail_lt100": 1, "depth_support_pass": 2}
    )
    assert [tuple(row[k] for k in ("B_high", "B_low", "max_disjoint_types_at_100_per_arm"))
            for row in capacity if row["donor"] == "P002" and row["tissue"] == "normal"] == [
        ("203", "185", "1"), ("207", "192", "1"),
    ]
    assert [(row["type_final_high"], row["type_final_low"], row["n_shared_between_methods"]) for row in p006] == [
        ("154", "543", "466"), ("119", "596", "466"),
    ]
    public = json.loads((CHECKS / "public_structured_findings.json").read_text(encoding="utf-8"))
    git = public["author_git"]
    assert git["default_history_commits"] == len(git["tree_search"]) == 26
    assert all(not tree["truncated"] and not tree["data_candidates"] for tree in git["tree_search"])
    assert all(entry.get("raw_evidence") for entry in git["readme_or_extensionless_docs_checked"])
    assets = json.loads((CHECKS / "public_retrieval.json").read_text(encoding="utf-8"))
    successes = [row for row in assets if row["status"] == "retrieved"]
    for row in successes:
        path = EVIDENCE / row["name"]
        assert path.stat().st_size == row["bytes"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]
    local_links = 0
    verification_path = CHECKS / "verification.json"
    for document in OUT.glob("*.md"):
        for raw in re.findall(r"\]\(([^)]+)\)", document.read_text(encoding="utf-8-sig")):
            if raw.startswith(("http://", "https://")):
                continue
            link = (document.parent / raw.strip("<>")).resolve()
            assert link == verification_path or link.is_file(), (document, link)
            local_links += 1
    receipt = {
        "planned_donor_condition_method_rows": len(capacity),
        "current_type_qualified_rows": len(current),
        "current_composition_eligible_rows": sum(int(row["current_qualified_types"]) >= 2 for row in capacity),
        "current_same_type_paired_donors_by_method": {"ucell_signed": 0, "bcs": 0},
        "planned_type_rows": len(planned),
        "numeric_within_type_depth_replay_rows": len(replay),
        "public_evidence_payloads_verified_by_sha256": len(successes),
        "local_markdown_links_verified": local_links,
    }
    verification_path.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return receipt


def main():
    output = {"target_native_axes": check_namespaces(), "independent_tissue": new_tissue_label_tables()}
    (CHECKS / "native_and_independent_metadata.json").write_text(
        json.dumps(output, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
    )
    output["verification"] = verify_delivery()
    print(json.dumps(output, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
