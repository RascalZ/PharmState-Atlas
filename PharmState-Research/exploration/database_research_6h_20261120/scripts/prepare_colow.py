"""Stage the original support and compute program scores from accepted author counts."""
import argparse
import gzip
import tarfile

from common import *
from scipy.io import mmread


def fixed_sets():
    fixed = jread(COLOW / "assets/derived_diagnostic_gene_sets.json")
    full = {p: fixed[p][FULL] for p in PROGRAMS}
    assert [len(full[p]) for p in PROGRAMS] == [194, 190, 159]
    apoptosis = full[PROGRAMS[2]]
    assert apoptosis.count("GPX1") == 1
    reduced = [g for g in apoptosis if g != "GPX1"]
    assert len(reduced) == len(set(reduced)) == 158
    cycle = jread(IND / "assets/proposed_program_gene_sets.json")["cycle_program"][VERSIONS[0]]
    result = {"cycle_program": cycle, **full, PROGRAMS[2] + "_158": reduced}
    assert len(cycle) == 312 and all(len(x) == len(set(x)) for x in result.values())
    metadata = INPUT / "colow_programs.json"
    if metadata.exists():
        assert jread(metadata) == result
    else:
        jwrite(metadata, result)
    return result


def prepare_baseline(audit):
    plan_file = COLOW / "inputs/frozen_units.csv"
    old = read(plan_file)
    assert old.dataset_id.value_counts().to_dict() == {PDAC: 12, HCMI: 4}
    archive = read(COLOW / "inputs/frozen_input_manifest.csv").set_index("path")
    rows = []
    for u in old.itertuples(index=False):
        root = COLOW / "inputs" / u.unit_id
        p = root / "prepare_receipt.json"
        audit.pin(p, "verified count-to-log1p(CP10k) receipt")
        prep = jread(p)
        assert prep["status"] == "PASS" and prep["n_cells"] == u.n_cells
        assert prep["protocol_sha256"] == sha(COLOW / "protocol.json")
        selected = root / "normalized_selected.bin"
        genes = root / "selected_genes.txt"
        cell_axis = root / "cell_ids.txt"
        audit.pin(selected, "archived native UMI-derived per-gene log1p(CP10k)",
                  prep["normalized_selected_sha256"])
        audit.pin(genes, "gene axis for the accepted normalized scores")
        union_source = COLOW / "assets/selected_gene_union.txt"
        audit.pin(union_source, "original canonical order of selected genes")
        assert sha(genes) == sha(union_source)
        audit.pin(cell_axis, "cell key axis for accepted normalized scores")
        paths = [Path(u.input_file), Path(u.support_file)]
        for p in paths:
            audit.pin(p, "original cell covariates and S/R labels or archived M2 support index",
                      archive.loc[str(p), "sha256"])
        previous = COLOW / "results/per_unit_validated" / (u.unit_id + "_")
        results = {k: previous.with_name(previous.name + k + ".csv")
                   for k in ("events", "thresholds", "support")}
        for p in results.values():
            audit.pin(p, "Fig. 2 validated full version counts, support or thresholds")
        for method in METHODS:
            case = SYNTH / "inputs/cases" / (u.unit_id+"__"+method+"__fixed_full.csv")
            if case.exists():
                audit.pin(case, "archived per-cell joint-low indicator for exact event replay")
        rows.append({"dataset_id": u.dataset_id, "unit_id": u.unit_id, "donor_id": u.donor_id,
                     "data_type": "single_nucleus" if u.dataset_id == HCMI else "single_cell",
                     "n_cells": u.n_cells, "source": loc(selected),
                     "case_file": task_rel(paths[0]), "support_file": task_rel(paths[1]),
                     "normalized": task_rel(selected), "genes": task_rel(genes), "cells": task_rel(cell_axis),
                     **{k: task_rel(v) for k, v in results.items()}})
    audit.save(CHECK / "r4_baseline_input_hashes.csv")
    write(INPUT / "colow_baseline.csv", rows)
    print("R4_BASELINE_INPUT_READY", len(rows), flush=True)


def read_author_matrix(source):
    """source maps 'matrix', 'barcodes', 'features' to open binary gzip streams."""
    with gzip.open(source["barcodes"], "rt", encoding="utf-8") as f:
        cells = [line.strip() for line in f]
    with gzip.open(source["features"], "rt", encoding="utf-8") as f:
        axis = [line.rstrip("\r\n").split("\t") for line in f]
    assert cells and all(cells) and len(cells) == len(set(cells))
    assert axis and all(len(row)==len(axis[0]) and len(row) >= 2 and row[0] and row[1] for row in axis)
    assert len({row[0] for row in axis}) == len(axis)
    if len(axis[0]) >= 3:
        assert all(row[2] == "Gene Expression" for row in axis)
    with gzip.open(source["matrix"], "rb") as f:
        counts = mmread(f).tocsc()
    raw_nnz = counts.nnz
    counts.sum_duplicates()
    counts.sort_indices()
    counts.eliminate_zeros()
    assert counts.shape == (len(axis), len(cells)) and counts.nnz > 0
    assert np.isfinite(counts.data).all() and np.all(counts.data > 0)
    assert np.array_equal(counts.data, np.floor(counts.data))
    totals = np.asarray(counts.sum(axis=0, dtype=np.int64)).ravel()
    assert np.all(totals > 0)
    return counts, totals, axis, cells, raw_nnz


def program_columns(counts, totals, axis, sets):
    from collections import Counter
    names = [row[1] for row in axis]
    frequencies = Counter(names)
    lookup = {g: i for i, g in enumerate(names) if frequencies[g] == 1}
    columns = {}
    report = []
    for program, genes in sets.items():
        missing = sorted(set(genes) - lookup.keys())
        report.append({"program": program, "n_expected": len(genes),
                       "n_unique_match": len(genes)-len(missing), "missing_or_ambiguous": "|".join(missing)})
        if missing:
            columns[program] = np.full(len(totals), np.nan)
            continue
        selected = counts[[lookup[g] for g in genes], :].toarray()
        columns[program] = np.log1p(selected * 10000 / totals[None, :]).mean(axis=0)
    return columns, report


def prepare_214295(audit, sets, roster):
    assert jread(CHECK / "r4_baseline_qa.json")["status"] == "PASS"
    design = jread(PRIOR / "independent_branch_freeze.json")
    archive = PROJECT / design["source_archive"]
    archive_receipts = read(PRIOR / "checks/independent_input_hashes.csv").set_index("path")
    audit.pin(archive, "original GSE214295 author counts and axes",
              archive_receipts.loc[loc(archive), "sha256"])
    meta = read(PRIOR / "tables/independent_unit_qualification.csv")
    assert meta.gsm.tolist() == roster and meta.donor_id.is_unique and meta.status.eq("PASS").all()
    qualification = {q["unit_id"]: q for q in jread(PRIOR / "checks/independent_read_and_score.json")["receipts"]}
    outputs = []
    coverage = []
    qc = []
    with tarfile.open(archive, "r:") as tar:
        names = [x.name for x in tar.getmembers() if x.isfile()]
        assert len(names) == len(set(names)) == 18
        for u in meta.itertuples(index=False):
            stem = u.gsm + "_" + u.pdo
            axes = {"matrix": "_matrix.mtx.gz", "barcodes": "_barcodes.tsv.gz", "features": "_genes.tsv.gz"}
            counts, totals, axis, cells, _ = read_author_matrix(
                {k: tar.extractfile(stem + suffix) for k, suffix in axes.items()})
            p = PRIOR / u.case_file
            audit.pin(p, "archived verified 1110-1 original labels, scores and cell depths", u.sha256)
            d = read(p, dtype={"cell_id": str})
            assert d.cell_id.tolist() == cells and len(cells) == u.n_cells
            assert np.array_equal(d.n_counts, totals) and np.array_equal(d.n_genes, np.diff(counts.indptr))
            assert int(counts.nnz) == qualification[u.unit_id]["nnz"]
            assert not any(row[1] == "GPX1" or row[0].split(".")[0] == "ENSG00000233276" for row in axis)
            cols, evidence = program_columns(counts, totals, axis, sets)
            errors = {}
            for k in ("cycle_program", *PROGRAMS[:2]):
                prior_y = d[k + "__" + VERSIONS[0]].to_numpy()
                errors[k] = float(np.max(np.abs(cols[k] - prior_y)))
                assert errors[k] < 1e-12
            assert np.isfinite(cols[PROGRAMS[2] + "_158"]).all()
            assert np.isnan(cols[PROGRAMS[2]]).all() and d[PROGRAMS[2] + "__" + VERSIONS[0]].isna().all()
            d[PROGRAMS[2] + "_158"] = cols[PROGRAMS[2] + "_158"]
            kept = ["cell_id", "n_counts", "D", "cycle_program__" + VERSIONS[0]]
            kept.extend(p + "__" + VERSIONS[0] for p in PROGRAMS)
            kept.append(PROGRAMS[2] + "_158")
            kept.extend(OX + "__" + m + "__" + k for m in METHODS for k in ("score", "label"))
            out = INPUT / "colow_214295" / u.unit_id / "cells.csv"
            write(out, d[kept])
            outputs.append({"dataset_id": u.dataset_id, "unit_id": u.unit_id, "donor_id": u.donor_id,
                            "gsm": u.gsm, "n_cells": len(cells), "data_type": "single_cell",
                            "case_file": task_rel(out), "source": loc(archive),
                            "legacy_hold_file": task_rel(PRIOR / "tables/independent_colow_effects.csv"),
                            "base_qualification": "PASS", "qualification_reason": ""})
            coverage.extend({"dataset_id": u.dataset_id, "unit_id": u.unit_id, "donor_id": u.donor_id,
                             "gsm": u.gsm, **rec} for rec in evidence)
            qc.append({"unit_id": u.unit_id, "axis_cells": len(cells), "axis_genes": len(axis),
                       "nnz": int(counts.nnz), "total_UMI": int(totals.sum()), "old_program_errors": errors,
                       "matrix_axis_validated_against_1110_1": True, "sha256_case_file": sha(out)})
            print("R4_214295_INPUT_READY", u.unit_id, len(cells), flush=True)
    audit.save(CHECK / "r4_gse214295_input_hashes.csv")
    write(TABLE / "gse214295_program_coverage.csv", coverage)
    write(INPUT / "colow_gse214295.csv", outputs)
    jwrite(CHECK / "r4_gse214295_adapter.json", {"status": "PASS", "units": qc, "time_beijing": now()})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("baseline", "gse214295"))
    args = parser.parse_args()
    plan = validate_freeze()["r4"]
    sets = fixed_sets()
    audit = SourceAudit()
    log_event("R4_" + args.stage, "start", "Prepare versioned co-low inputs",
              ("statistical-analysis",))
    if args.stage == "baseline":
        prepare_baseline(audit)
    else:
        prepare_214295(audit, sets, plan["GSE214295_roster"])


if __name__ == "__main__":
    main()
