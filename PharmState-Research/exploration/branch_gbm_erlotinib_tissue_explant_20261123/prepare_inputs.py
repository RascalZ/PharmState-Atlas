"""Record the eight source positions and freeze analysis choices before reading any effects."""
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
from pathlib import Path

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
REPAIR = EXP.parent
PROJECT = REPAIR.parent
PRIOR = EXP / "branch_gbm_erlotinib_regions_20261123"
FOLLOW = PRIOR / "followup_malignant_cycle_20261123"
ELIG = REPAIR / "eligibility"
AXES = ELIG / "r1_five_20261105_review/sources"
RAW_DIR = ELIG / "r1_input_completion_20261105/sources"
AUTHOR = PROJECT / "NEW/data/confirmed/GSE173278/source"
PILOT = EXP / "cross_cancer_state_pilot_20261109"
REF = EXP / "cross_cancer_state_refinement_20261110"
R3 = EXP / "r3_cycle_overlap_and_controls_20261120"
DATASET = "GSE173278"
SIG = "sig-21304"
REPLAY = "GSM5264682"
SOFT = REPAIR / "identity/studies/sources/GSE173278.metadata.soft.txt"
BC = AXES / f"{DATASET}_scRNAseq_all_cells_barcodes.tsv.gz"
GENES = AXES / f"{DATASET}_scRNAseq_all_cells_genes.tsv.gz"
RAW_META = AXES / f"{DATASET}_scRNAseq_all_cells_metadata.csv.gz"
RAW = RAW_DIR / f"{DATASET}_scRNAseq_all_cells_counts_matrix.mtx.gz"
QC_META = AUTHOR / f"{DATASET}_scRNAseq_filtered_cells_metadata.csv.gz"
QC_BC = AUTHOR / f"{DATASET}_scRNAseq_filtered_cells_barcodes.tsv.gz"

# Source identities and repeat choices are independent of all new scores.
POSITIONS = {
    ("JK125", 1): ("GSM5264680", "GSM5264681"),
    ("JK125", 2): ("GSM5264686", "GSM5264687"),
    ("JK152", 1): ("GSM5264739",),
    ("JK152", 2): ("GSM5264743",),
    ("JK153", 1): ("GSM5264747",),
    ("JK153", 2): ("GSM5264751",),
    ("JK156", 1): ("GSM5264755",),
    ("JK156", 2): ("GSM5264759", "GSM5264760"),
}
SPECIAL = {
    "GSM5264680": ("primary_representative", "same author-numbered tissue stem tis_1 as GSM5264681; larger author-QC library is the fixed representative, repeat level unverified"),
    "GSM5264681": ("alternate_library", "same author-numbered tissue stem tis_1 as GSM5264680; repeat level unverified; assessed independently for sensitivity"),
    "GSM5264687": ("unresolved_relation", "tis_2_r1 suffix in author title; relation to tis_1 and preparation not resolved; report individually"),
    "GSM5264760": ("unresolved_relation", "tis_2_br suffix in author title; relation to tis_1 and preparation not resolved; report individually"),
}


def sha256(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def save_json(path, data):
    p = Path(path)
    tmp = p.with_suffix(p.suffix + ".part")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp.replace(p)


def read_csv(path):
    opener = gzip.open if Path(path).suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def csv_to(path, rows):
    assert rows
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".part")
    with tmp.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def axis_names(path):
    with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
        return [line.strip() for line in stream]


def source_samples(path):
    states = {}
    row = None
    for line_no, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        if line.startswith("^SAMPLE = "):
            gsm = line.split(" = ", 1)[1].strip()
            row = states[gsm] = {"line": line_no}
        elif line.startswith("^"):
            row = None
        elif row is not None and line.startswith("!Sample_") and " = " in line:
            key, val = line.split(" = ", 1)
            row.setdefault(key, []).append(val)
    return states


def cell_meta():
    all_rows = read_csv(RAW_META)
    author = read_csv(QC_META)
    full_names = [d["cell_name"] for d in all_rows]
    filtered_names = [d["cell_name"] for d in author]
    assert full_names == axis_names(BC) and len(set(full_names)) == len(full_names) == 86532
    assert filtered_names == axis_names(QC_BC) and len(set(filtered_names)) == len(filtered_names) == 75075
    full_index = {d["cell_name"]: d for d in all_rows}
    assert set(filtered_names) <= set(full_names)
    judged = {d["cell_name"]: d for d in author}
    for key, row in judged.items():
        assert all(full_index[key][field] == row[field] for field in ("sample", "patient", "reg_stg")), key
    by_sample = defaultdict(list)
    for column, row in enumerate(all_rows, 1):
        by_sample[row["sample"]].append((column, row, judged.get(row["cell_name"])))
    return by_sample


def main():
    frozen = OUT / "protocol.json"
    if frozen.exists():
        protocol = read_json(frozen)
        assert sha256(OUT / "tables/01_sample_label_counts.csv") == protocol["sample_table_sha256"]
        assert sha256(OUT / "cache/selected_columns.csv") == protocol["column_table_sha256"]
        print("REUSE_FROZEN", len(POSITIONS), "positions", flush=True)
        return
    by_sample = cell_meta()
    soft = source_samples(SOFT)
    past = read_csv(PRIOR / "tables/common_unit_effects.csv")
    frozen_explants = {}
    for row in past:
        key = (row["patient_id"], int(row["region"]))
        if key in POSITIONS:
            frozen_explants.setdefault(key, {})[row["gsm"]] = row
    assert sum(map(len, frozen_explants.values())) == 16 and all(frozen_explants.values())
    assert set(frozen_explants) == set(POSITIONS)
    assert {r["gsm"] for r in frozen_explants["JK125", 1].values()} == {REPLAY}

    roster, counts, axes, explants, slots = [], [], [], [], []
    for (donor, region), candidates in POSITIONS.items():
        explant_ids = "|".join(sorted(frozen_explants[donor, region]))
        slots.append({"donor": donor, "region": region, "source_specimen": f"{donor}_reg{region}",
                      "original_GSM_candidates": "|".join(candidates), "archived_explant_GSMs": explant_ids})
        for gsm, row in sorted(frozen_explants[donor, region].items()):
            title = row["source_title"].removesuffix(" [scRNA-seq]")
            xx = by_sample[title]
            author_qc = sum(d[2] is not None for d in xx)
            assert author_qc == int(row["n_cells"])
            explants.append({"donor": donor, "region": region, "gsm": gsm, "source_sample": title,
                             "unit_id": row["unit_id"], "n_all_cellranger": len(xx),
                             "n_author_qc": author_qc, "n_malignant": sum(d[2] is not None and d[2]["cell_type"]=="malignant" for d in xx),
                             "source_case": str((R3 / row["case_source"]).resolve())})
        for gsm in (*candidates, *((REPLAY,) if (donor, region)==("JK125", 1) else ())):
            evidence = soft[gsm]
            title = evidence["!Sample_title"][0].removesuffix(" [scRNA-seq]")
            info = evidence["!Sample_characteristics_ch1"]
            assert f"patient id: {donor}" in info and "tumour type: primary" in info
            raw_rows = by_sample[title]
            assert raw_rows and all(r["patient"]==donor and r["reg_stg"]==f"reg{region}" for _,r,_ in raw_rows)
            if gsm == REPLAY:
                role, note = "external_replay_fixture", "fixed numbered first-generation explant in the archived comparison"
                assert all(r["source"]=="org" for _,r,_ in raw_rows)
            else:
                assert "sample type: tissue" in info and all(r["source"]=="tis" for _,r,_ in raw_rows)
                role, note = SPECIAL.get(gsm, ("primary_candidate", "author-named numbered tis_1; donor, region, source and sample match"))
            qc_rows = [(i,r,t) for i,r,t in raw_rows if t is not None]
            type_counts = Counter((t["cell_type"] or "NA") for _,_,t in qc_rows)
            recorded = {
                "donor": donor, "region": region, "gsm": gsm, "source_sample": title, "geo_soft_line": evidence["line"],
                "material": "explant" if gsm==REPLAY else "tissue", "analysis_role": role, "identity_note": note,
                "paired_archived_explant_GSMs": explant_ids, "n_all_cellranger": len(raw_rows), "n_unique_source_cell_ids": len(raw_rows),
                "n_author_qc": len(qc_rows), "n_author_annotation_matched": len(qc_rows),
                "n_no_filtered_author_record": len(raw_rows)-len(qc_rows),
                "n_author_type_unknown_in_qc": type_counts.get("NA",0),
                "n_malignant": type_counts.get("malignant",0),
                "n_other_known": sum(v for k,v in type_counts.items() if k not in ("NA","malignant")),
                "n_duplicate_full_cell_names": 0, "n_alignment_conflicts": 0,
            }
            roster.append(recorded)
            count_categories = {"malignant", "endothelial", "fibroblast", "immune", "oligodendrocyte", "neuron", "NA"}
            assert set(type_counts) <= count_categories
            for typ in sorted(count_categories):
                counts.append({"gsm": gsm, "donor":donor, "region":region, "cohort":"author_QC", "cell_type":typ, "n_cells":type_counts.get(typ,0)})
            counts.append({"gsm":gsm,"donor":donor,"region":region,"cohort":"not_in_author_QC", "cell_type":"unknown", "n_cells":len(raw_rows)-len(qc_rows)})
            for n, (i,r,t) in enumerate(qc_rows):
                axes.append({"gsm":gsm, "matrix_column_1based":i, "local_column_0based":n, "cell_id":r["cell_name"],
                             "author_cell_type":t["cell_type"] if t["cell_type"] and t["cell_type"]!="NA" else "unlabeled_author"})
    assert len(roster)==12 and sum(r["material"]=="tissue" for r in roster)==11
    n_qc = {row["gsm"]:row["n_author_qc"] for row in roster}
    assert n_qc["GSM5264680"] > n_qc["GSM5264681"]
    assert len({r["matrix_column_1based"] for r in axes})==len({r["cell_id"] for r in axes})==len(axes)
    csv_to(OUT/"tables/00_position_roster.csv",slots)
    csv_to(OUT/"tables/01_sample_label_counts.csv",roster)
    csv_to(OUT/"tables/01_author_type_counts.csv",counts)
    csv_to(OUT/"tables/01_explant_roster.csv",explants)
    csv_to(OUT/"cache/selected_columns.csv",axes)
    raw_receipt = read_json(ELIG/"r1_input_completion_20261105/inputs/GSE173278/validation.json")
    release = read_json(REPAIR/"current_repair_release.json")
    srcs = [SOFT, BC, GENES, RAW_META, QC_META, QC_BC, PRIOR/"tables/common_unit_effects.csv",
            FOLLOW/"protocol.json", FOLLOW/"tables/unit_cycle_estimates.csv", FOLLOW/"fit_cycle.R",
            PILOT/"run_scores.py", PILOT/"score_adapter.R", PILOT/"run_states.py",
            PILOT/"assets/drug_signatures.json", PILOT/"assets/proposed_program_gene_sets.json",
            REF/"support_lib.R", R3/"scripts/pair_cycle.R",
            REPAIR/"current_repair_release.json", REPAIR/release["active_eligibility_errata"]]
    protocol = {
        "frozen_at": datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        "scope": "Exploratory direction comparison in the eight planned locations from four donors.",
        "scientific_method_gate": release["scientific_method_gate"],
        "material_unit": "GEO/SOFT, full author cell-name axes and frozen numbered explant roster. One fixed tissue representative per position.",
        "repeat_policy": "GSM5264680 is the larger author-QC library under the JK125 region-1 tis_1 stem; retain GSM5264681 as a separately scored substitution. Do not combine these or count them as independent biological tissue blocks. GSM5264687 and GSM5264760 have unresolved repeat/preparation suffixes and are diagnostic only.",
        "scoring_population": "Exact inclusion in author QC barcode and metadata axes (as replayed for archived explant). Author cell type unavailable remains unknown. Raw UMI columns only; full 29127-gene row axis/whole-gene library sizes.",
        "grouping": "Archived sig-21304, independent UCell and Beyondcell scores per sample. Strict quartile labels in QC cells, then subset to author-malignant. Original expression/coverage/missing/tie gates.",
        "methods": ["ucell_signed","bcs"],
        "endpoint": "M1 high minus low coefficient at 164 genes; archived 312-gene sensitivity on same units.",
        "replay": "GSM5264682 from original raw matrix before tissue scoring; verify per-cell scores, QC cells, malignant group and overlap counts, and both archived M1 coefficients.",
        "eligibility": "Original M1 checks. Freeze and write all eligibility decisions before any tissue outcome coefficient is computed. Include both methods' eligible common units for material pairing.",
        "aggregation": "Equal biological units within a material and position; donors equally weighted. Exact signs with explicit nonzero abs <0.01 flag. Count donors with 0, 1 or 2 eligible positions separately.",
        "cross_material_depth": "Sensitivity at eligible positions per method: intersect own-support M1 depth windows of all common eligible units. Refit each constituent in the common interval against the archived M1 rank/bin/support gates. Only report magnitude comparison when both materials meet the gate.",
        "additional_sensitivity": "Replace the JK125 region-1 representative with its alternate only if each method and version is eligible. Leave one eligible biological unit out at a time in multiunit positions. When any unit's untrimmed high vs low malignant fraction differs by at least 20 percentage points in a common eligible position, attempt malignant-first rank sensitivity on the same units.",
        "sources_sha256": {str(p):sha256(p) for p in srcs},
        "raw_pinned_sha256": raw_receipt["source_sha256"],
        "raw_pinned_size": 780872226,
        "sample_table_sha256": sha256(OUT/"tables/01_sample_label_counts.csv"),
        "column_table_sha256": sha256(OUT/"cache/selected_columns.csv"),
        "explant_roster_sha256": sha256(OUT/"tables/01_explant_roster.csv"),
        "within_chat_audit": "Independent branch, current chat outside central supervision registry. Local frozen plan and receipts.",
    }
    save_json(frozen,protocol)
    print("FROZEN",len(slots),"positions",len(axes),"QC matrix columns incl. replay",
          [(r["gsm"],r["n_all_cellranger"],r["n_author_qc"],r["n_malignant"]) for r in roster],flush=True)

if __name__ == "__main__":
    main()
