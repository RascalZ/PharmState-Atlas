"""Replay DMSO, then qualify and score one author ICM matrix at a time."""
import argparse
import gc
import gzip
import os
import re
import shutil
import subprocess
import sys
from contextlib import ExitStack
from pathlib import Path
from urllib.parse import urlsplit, urlunsplit

BRANCH = Path(__file__).resolve().parent
OLD = BRANCH.parent / "database_research_6h_20261120"
REPAIR = BRANCH.parents[1]
PROJECT = REPAIR.parent
TMP = BRANCH / "cache" / "tmp"
os.environ.update({
    name: "1" for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                           "RCPP_PARALLEL_NUM_THREADS", "R_DATATABLE_NUM_THREADS", "NUMEXPR_NUM_THREADS")
})
os.environ["MPLCONFIGDIR"] = str(BRANCH / "cache" / "matplotlib")
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

sys.path.insert(0, str(OLD / "scripts"))
import prepare_gse296813 as archived
from common import IND, METHODS, OX, R, SENS, jread, jwrite, now, read, sha, write
from prepare_colow import fixed_sets, program_columns, read_author_matrix
import numpy as np
import pandas as pd
import psutil
from threadpoolctl import threadpool_limits


INPUTS = BRANCH / "inputs"
TABLES = BRANCH / "tables"
CHECKS = BRANCH / "checks"
PROTOCOL = BRANCH / "protocol.json"
GEO = IND / "metadata/GSE296813_records.json"
ARCHIVED_CASES = OLD / "inputs/colow_gse296813.csv"
ARCHIVED_RESULT = OLD / "tables/colow_gse296813.csv"
ARCHIVED_RECEIPT = OLD / "checks/r4_gse296813_adapter.json"
DOWNLOAD_RECEIPT = OLD / "checks/gse296813_download.json"
OLD_GROUPS = OLD / "tables/gse296813_group_counts.csv"
DS = "GSE296813"
SUFFIX = {"matrix": "matrix.mtx.gz", "features": "features.tsv.gz", "barcodes": "barcodes.tsv.gz"}


def signature():
    sig, = [s for s in jread(archived.SIGS) if s["signature_id"] == OX]
    assert sig["study"] == "CTRP" and sig["measured_drug"] == "oxaliplatin"
    return sig


def rel(path):
    return Path(os.path.relpath(path, BRANCH)).as_posix()


def launch_r(script, arguments, log):
    log.parent.mkdir(parents=True, exist_ok=True)
    command = [str(R), "--vanilla", rel(script), *arguments]
    with log.open("wb") as stream:
        result = subprocess.run(command, cwd=BRANCH, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{script.name} exited {result.returncode}. See {rel(log)}")


def metadata():
    protocol = jread(PROTOCOL)
    old_sources = jread(DOWNLOAD_RECEIPT)
    assert sha(GEO) == old_sources["records_sha256"]
    assert sha(archived.PDF) == old_sources["publication"]["publisher_version_sha256"]
    records = jread(GEO)
    series, = [r for r in records if r["entity"] == "^SERIES" and r["id"] == DS]
    assert "SubSeries of: GSE296820" in series["!Series_relation"]
    samples = {r["id"]: r for r in records if r["entity"] == "^SAMPLE"}
    assert set(samples) == set(series["!Series_sample_id"]) == (
        {gsm for model in protocol["roster"].values() for gsm in model.values()} | set(protocol["excluded"])
    )
    output = {}
    for model, arms in protocol["roster"].items():
        for arm, gsm in arms.items():
            source = samples[gsm]
            name = "scRNA_" + model + ("_ICM" if arm == "ICM" else "")
            assert source["!Sample_title"] == [name] and source["!Sample_description"] == ["Library name: " + name]
            assert source["!Sample_taxid_ch1"] == ["9606"] and source["!Sample_platform_id"] == ["GPL24676"]
            assert source["!Sample_library_strategy"] == ["RNA-Seq"]
            fields = source["!Sample_characteristics_ch1"]
            assert "cell line: " + model in fields and "cell type: Patient derived organoids" in fields
            assert ("treatment: Inflachromene" in fields) == (arm == "ICM")
            assert "cell_ranger/3.1.0 counts function" in source["!Sample_data_processing"]
            assert "Assembly: refdata-gex-GRCh38-2020-A" in source["!Sample_data_processing"]
            assert any("Reagent Kits v3.1" in line for line in source["!Sample_extract_protocol_ch1"])
            stem = gsm + "_Pan" + model[3:] + ("_ICM." if arm == "ICM" else "_Ctrl.")
            links = [urlsplit(v) for k, values in source.items() if k.startswith("!Sample_supplementary_file")
                     for v in values]
            assert len(links) == len(SUFFIX)
            files = {}
            for kind, suffix in SUFFIX.items():
                path = f"/geo/samples/GSM8977nnn/{gsm}/suppl/{stem}{suffix}"
                link, = [x for x in links if x.path == path]
                assert link.netloc == "ftp.ncbi.nlm.nih.gov" and not link.query and not link.fragment
                files[kind] = {"name": stem + suffix, "url": urlunsplit(link._replace(scheme="https"))}
            output[gsm] = {
                "gsm": gsm, "model": model, "donor_id": DS + "::" + model[3:-1], "condition": arm,
                "dataset_id": DS, "unit_id": DS + "_" + model, "library": name,
                "organism": "Homo sapiens", "sequencer_platform": "GPL24676 Illumina NovaSeq 6000",
                "chemistry": "10x Chromium Next GEM Single Cell 3-prime v3.1",
                "count_reference": "Cell Ranger 3.1.0, refdata-gex-GRCh38-2020-A",
                "treatment": "30 uM inflachromene" if arm == "ICM" else "DMSO vehicle",
                "sampling_time": "Paper scRNA-seq STAR Methods: barcoding on day 7",
                "batch_lane_and_passage": "not reported per library",
                "replicates": "one GEO library per model/condition; no identifiable technical or biological repeat",
                "record_url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}", "files": files,
            }
    normal = samples["GSM8977485"]
    assert "cell line: PDO3N" in normal["!Sample_characteristics_ch1"]
    return output


def write_identity(samples):
    write(TABLES / "sample_identity.csv", [{k: v for k, v in item.items() if k != "files"}
                                          for item in samples.values()])
    write(TABLES / "excluded_samples.csv", [{"gsm": "GSM8977485", "model": "PDO3N", "donor_id": DS+"::3",
                                            "reason": "normal same-donor culture; outside tumor PDO endpoint"}])
    jwrite(INPUTS / "author_sources.json", {
        "checked_at": now(), "paper": "https://pubmed.ncbi.nlm.nih.gov/42636797/",
        "supplement_series": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296820",
        "records_path": rel(GEO), "records_sha256": sha(GEO), "published_pdf_sha256": sha(archived.PDF),
        "samples": samples,
    })


def verify_controls(samples):
    cases = read(ARCHIVED_CASES)
    approvals = {r["gsm"]: r for r in jread(ARCHIVED_RECEIPT)["units"]}
    assert set(cases.gsm) == {item["gsm"] for item in samples.values() if item["condition"] == "DMSO"}
    assert cases.donor_id.is_unique and cases.base_qualification.eq("PASS").all()
    old_groups = read(OLD_GROUPS).set_index(["gsm", "method"], verify_integrity=True)
    _, classify, _ = archived.archived_formulas(signature())
    paths, source_hashes = [], {}
    for row in cases.itertuples(index=False):
        assert row.unit_id == samples[row.gsm]["unit_id"] and row.donor_id == samples[row.gsm]["donor_id"]
        file = OLD / row.case_file
        pin = approvals[row.gsm]
        assert pin["status"] == "PASS" and pin["case_sha256"] == sha(file) and row.n_cells == pin["cells"]
        source_hashes[row.gsm] = {"file": rel(file), "sha256": pin["case_sha256"]}
        complete = read(file)
        assert len(complete) == row.n_cells and complete.cell_id.is_unique
        np.testing.assert_allclose(complete.D, np.log1p(complete.n_counts), rtol=0, atol=1e-12)
        for method in METHODS:
            pred = OX + "__" + method
            labels, info = classify(complete[pred + "__score"].to_numpy())
            np.testing.assert_array_equal(labels, complete[pred + "__label"])
            reference = old_groups.loc[(row.gsm, method)]
            for key, value in info.items():
                if isinstance(value, (float, np.floating)):
                    assert np.isclose(value, reference[key], atol=1e-14, rtol=0, equal_nan=True), (row.gsm, method, key)
                else:
                    assert value == reference[key], (row.gsm, method, key)
        paths.append(rel(file))
    sets_path = OLD / "inputs/colow_programs.json"
    assert sets_path.is_file() and jread(sets_path) == fixed_sets()
    shutil.copyfile(sets_path, INPUTS / "colow_programs.json")
    cases["case_file"] = paths
    cases["legacy_hold_file"] = rel(OLD / "GSE296813_资格核查.md")
    write(INPUTS / "colow_gse296813.csv", cases)
    launch_r(OLD / "scripts/colow.R", ["gse296813"], CHECKS / "control_replay_R.log")
    results = TABLES / "colow_gse296813.csv.part"
    supports = TABLES / "colow_gse296813_support.csv.part"
    actual = read(results)
    expected = read(ARCHIVED_RESULT)
    keys = ["gsm", "method", "version"]
    ignore = {"case_source", "archived_outcome_source"}
    fields = [k for k in expected.columns if k not in ignore]
    pd.testing.assert_frame_equal(actual[fields].sort_values(keys).reset_index(drop=True),
                                  expected[fields].sort_values(keys).reset_index(drop=True),
                                  check_exact=False, rtol=0, atol=1e-12)
    ap158 = actual[actual.version.eq(SENS)].copy()
    assert len(ap158) == 8 and ap158.status.eq("ESTIMABLE_ACTUAL").all()
    means = ap158.groupby("method").difference_pp.mean().to_dict()
    assert {k: round(v, 2) for k, v in means.items()} == {"bcs": 12.30, "ucell_signed": 8.20}
    assert round(ap158.query("gsm=='GSM8977490' and method=='ucell_signed'").difference_pp.iloc[0],2)==.20
    os.replace(results, TABLES / "dmso_reproduction.csv")
    os.replace(supports, TABLES / "dmso_reproduction_support.csv")
    jwrite(CHECKS / "control_replay.json", {
        "status": "PASS", "time": now(), "protocol_sha256": sha(PROTOCOL), "archive_sha256": sha(ARCHIVED_RESULT),
        "archived_R_sha256": sha(OLD / "scripts/colow.R"), "verified_fields": fields,
        "read_only_cell_inputs": source_hashes, "labels_thresholds_and_counts_reproduced": 8,
        "rows_158": 8, "rows_159_HOLD": 8, "equal_donor_means_pp": means,
        "dmso_reproduction_sha256": sha(TABLES / "dmso_reproduction.csv"),
    })
    print("DMSO_REPLAY_PASS", means, flush=True)


def resources(gsm, bytes_needed):
    mem = psutil.virtual_memory().available
    disk = shutil.disk_usage(BRANCH).free
    free = {"time": now(), "gsm": gsm, "available_RAM_GiB": mem/2**30,
            "available_branch_disk_GiB": disk/2**30, "priority": "below normal", "native_threads": 1}
    with (CHECKS / "resource_checks.jsonl").open("a", encoding="utf-8") as f:
        import json
        f.write(json.dumps(free) + "\n")
    # Budget at least 1.5 GiB for the sparse reader and 1 GiB of host headroom.
    if mem < 2.5 * 2**30 or disk < bytes_needed:
        raise ValueError(f"resource_HOLD: available RAM {mem/2**30:.2f} GiB, disk {disk/2**30:.2f} GiB")
    return free


def fetch(gsm, info, kind):
    name = info["name"]
    cache = BRANCH / "cache" / "downloads" / gsm
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / name
    archived_barcode = PROJECT / "NEW/evidence/search/geo_sra/small_metadata" / name
    if kind == "barcodes" and archived_barcode.is_file():
        return archived_barcode, {"status": "reused_author_axis", "url": info["url"],
                                 "path": rel(archived_barcode), "sha256": sha(archived_barcode),
                                 "bytes": archived_barcode.stat().st_size}
    receipt = cache / f"{kind}_receipt.json"
    if path.exists() and receipt.exists():
        saved = jread(receipt)
        if saved["url"] == info["url"] and saved.get("sha256") == sha(path):
            return path, saved
    part = path.with_suffix(".gz.part")
    limit = "250000000" if kind == "matrix" else "5000000"
    cmd = ["curl.exe", "--proto", "=https", "--ssl-revoke-best-effort", "--fail", "--location",
           "--connect-timeout", "15", "--max-time", "180", "--retry", "1", "--retry-delay", "3",
           "--max-filesize", limit, "--silent", "--show-error", "--output", str(part),
           "--write-out", "%{http_code}", info["url"]]
    reply = subprocess.run(cmd, cwd=BRANCH, capture_output=True, encoding="utf-8", errors="replace")
    entry = {"status": "HOLD", "time": now(), "url": info["url"], "http_status": reply.stdout,
             "exit_code": reply.returncode, "error": reply.stderr.strip()}
    if reply.returncode == 0 and reply.stdout == "200" and part.exists():
        with part.open("rb") as f:
            valid = f.read(2) == b"\x1f\x8b"
        if valid:
            os.replace(part, path)
            entry |= {"status": "PASS", "path": rel(path), "sha256": sha(path), "bytes": path.stat().st_size}
    jwrite(receipt, entry)
    if entry["status"] == "HOLD":
        raise ValueError(f"public_{kind}_retrieval_failed (HTTP {reply.stdout}, curl {reply.returncode}); {rel(receipt)}")
    return path, entry


def feature_list(file):
    with gzip.open(file, "rt", encoding="utf-8") as f:
        return [line.rstrip("\r\n").split("\t") for line in f]


def control_sources(item):
    matrix = OLD / "inputs" / "gse296813_counts" / item["files"]["matrix"]["name"]
    dirs = IND / "downloads" / DS
    return {"matrix": matrix, **{k: dirs / v["name"] for k, v in item["files"].items() if k != "matrix"}}


def reconstruct_arm(paths, reference_axis, folder, check_source_fixture=True):
    """Use the archived R4 prepare functions and the original R UCell adapter."""
    folder.mkdir(parents=True, exist_ok=True)
    sets = jread(INPUTS / "colow_programs.json")
    sig = signature()
    with ExitStack() as inputs, threadpool_limits(limits=1):
        X, totals, axis, cells, raw_nnz = read_author_matrix({
            k: inputs.enter_context(path.open("rb")) for k, path in paths.items()
        })
    assert raw_nnz == X.nnz, "repeated or explicit zero entries on the author matrix"
    expected_barcodes = re.compile(r"[ACGTN]+-[0-9]+")
    assert all(expected_barcodes.fullmatch(x) for x in cells), "native barcode format mismatch"
    assert sorted(axis) == sorted(reference_axis), "author feature axis differs from DMSO by ID, symbol, or type"
    prog, coverage = program_columns(X, totals, axis, sets)
    assert all(np.isfinite(prog[key]).all() for key in ("cycle_program", "EMT_program", "hypoxia_program", "apoptosis_program_158")), "required genes missing or ambiguous"
    sym = pd.Series([r[1] for r in axis])
    unique = set(sym[~sym.duplicated(keep=False)])
    genes = [g if g in unique else f"__AMBIGUOUS_NATIVE_ROW_{i}" for i, g in enumerate(sym)]
    for arm in ("up", "down"):
        missing = sorted(set(sig[arm]) - unique)
        hit = len(set(sig[arm])) - len(missing)
        assert hit >= 200, f"signature arm {arm} has {hit} exact feature matches"
        coverage.append({"program": OX+"__"+arm, "n_expected": len(set(sig[arm])),
                         "n_unique_match": hit, "missing_or_ambiguous": "|".join(missing)})
    write_bin, classify, bcs_formula = archived.archived_formulas(sig)
    bc = bcs_formula(X, genes)[OX]
    if check_source_fixture:
        ix = np.unique(np.linspace(0, len(cells)-1, 12, dtype=int))
        fixture = folder / "fixture"
        tiny = X[:, ix]
        fixture_ids = [cells[i] for i in ix]
        write_bin(fixture, tiny, genes, fixture_ids)
        jwrite(fixture / "assets/drug_signatures.json", [sig])
    write_bin(folder, X, genes, cells)
    jwrite(folder / "assets/drug_signatures.json", [sig])
    dimensions = {"features": len(axis), "cells": len(cells), "nnz": int(X.nnz), "total_UMI": int(totals.sum()),
                  "integer_positive_STORED_UMI": True, "barcodes_unique_within_library": True,
                  "feature_ids_unique": True, "exact_feature_identity_with_DMSO": True,
                  "feature_order_same_as_DMSO": axis == reference_axis}
    del X
    gc.collect()
    launch_r(archived.ADAPTER, [rel(folder), rel(folder), "full"], folder / "adapter_R.log")
    u = read(folder / "ucell.csv").set_index("cell", verify_integrity=True)
    assert u.index.tolist() == cells
    rec = jread(folder / "R_receipt.json")
    assert (rec["n_cells"], rec["n_genes"], rec["total_UMI"], rec["UCell"]) == (
        len(cells), len(genes), int(totals.sum()), "2.8.0"
    )
    if check_source_fixture:
        rc = subprocess.run([str(R), "--vanilla", rel(archived.AUTHOR), rel(fixture), rel(fixture)],
                            cwd=BRANCH, capture_output=True)
        (fixture / "adapter_author.log").write_bytes(rc.stdout + rc.stderr)
        assert rc.returncode in (0, 3221225477, -1073741819) and b"AUTHOR_COMPLETE" in rc.stdout, "archived author Beyondcell fixture failed"
        author = read(fixture / "author_bcs.csv").set_index("signature_id", verify_integrity=True)
        ref = author.loc[OX, fixture_ids].to_numpy(dtype=float)
        keep = np.isfinite(bc["bcs"][ix])
        assert keep.any() and np.isfinite(ref[keep]).all()
        rec["bc_author_fixture_max_abs"] = float(np.max(np.abs(ref[keep] - bc["bcs"][ix][keep])))
        assert rec["bc_author_fixture_max_abs"] < .0051
        from scipy.stats import rankdata
        ranks = np.minimum(rankdata(-tiny.toarray(), axis=0, method="average"),1500)
        lookup = {name:i for i,name in enumerate(genes)}
        rec["ucell_fixture_max_abs"] = 0.0
        for arm in ("up", "down"):
            rows = [lookup[g] for g in sig[arm] if g in lookup]
            n = len(rows)
            floor = n * (n+1) / 2
            reference = 1 - (ranks[rows].sum(axis=0) - floor)/(n*1500 - floor)
            got = u.loc[fixture_ids, OX+"__"+arm].to_numpy()
            rec["ucell_fixture_max_abs"] = max(rec["ucell_fixture_max_abs"], float(np.max(np.abs(reference-got))))
        assert rec["ucell_fixture_max_abs"] < 1e-12
    signed_ucell = np.where(bc["eligible"], (u[OX+"__up"]-u[OX+"__down"]).to_numpy(), np.nan)
    columns = {k + "__common_raw4" if k != "apoptosis_program_158" else k: v for k,v in prog.items()}
    groups = []
    for method, values in zip(METHODS, (signed_ucell, bc["bcs"])):
        labels, group = classify(values)
        columns[OX+"__"+method+"__score"] = values
        columns[OX+"__"+method+"__label"] = labels
        groups.append({"method": method, **group})
    case = folder / "cells.csv"
    write(case, pd.DataFrame({"cell_id": cells, "n_counts": totals, "D": np.log1p(totals), **columns}))
    write(folder / "coverage.csv", coverage)
    write(folder / "groups.csv", groups)
    return case, dimensions, rec


def build_model(model, samples, force=False):
    roster = jread(PROTOCOL)["roster"][model]
    gsm = roster["ICM"]
    sample = samples[gsm]
    box = INPUTS / "icm" / gsm
    receipt = box / "qualification.json"
    if receipt.exists() and not force:
        prior = jread(receipt)
        if (prior.get("status") == "PASS" and prior.get("protocol_sha256") == sha(PROTOCOL)
                and (box / "cells.csv").is_file() and prior["case_sha256"] == sha(box / "cells.csv")):
            print("RESUME_FROM_VERIFIED", model, gsm, flush=True)
            return
    status = {"model": model, "gsm": gsm, "time": now(), "status": "HOLD", "protocol_sha256": sha(PROTOCOL)}
    print("ICM_START", model, gsm, flush=True)
    try:
        resources(gsm, 2**30)
        paths, source_records = {}, {}
        for kind in ("barcodes", "features", "matrix"):
            paths[kind], source_records[kind] = fetch(gsm, sample["files"][kind], kind)
        resources(gsm, 2**30)
        reference_path = control_sources(samples[roster["DMSO"]])["features"]
        case, dimensions, adapter = reconstruct_arm(paths, feature_list(reference_path), box)
        status |= {"status": "PASS", "reason": "", "source_files": source_records,
                   "dmso_reference_features_sha256": sha(reference_path), "data": dimensions, "adapter": adapter,
                   "case_file": rel(case), "case_sha256": sha(case)}
        print("ICM_MATRIX_PASS", model, dimensions["cells"], dimensions["nnz"], flush=True)
    except (AssertionError, ValueError, RuntimeError, OSError, MemoryError) as error:
        status["reason"] = str(error) or "author_matrix_or_score_adapter_verification_failed"
        print("ICM_HOLD", model, status["reason"], flush=True)
    jwrite(receipt, status)


def write_arm_index(samples):
    rows = []
    controls = read(INPUTS / "colow_gse296813.csv").set_index("gsm", verify_integrity=True)
    for gsm, sample in samples.items():
        base = {k: sample[k] for k in ("dataset_id", "unit_id", "model", "donor_id", "gsm", "condition")}
        if sample["condition"] == "DMSO":
            source = controls.loc[gsm]
            info = {"status": "PASS", "reason": "", "case_file": source.case_file, "n_cells": int(source.n_cells)}
        else:
            receipt = INPUTS / "icm" / gsm / "qualification.json"
            check = jread(receipt) if receipt.exists() else {"status": "HOLD", "reason": "model_pending"}
            info = {"status": check["status"], "reason": check["reason"], "case_file": check.get("case_file", ""),
                    "n_cells": check.get("data", {}).get("cells")}
        rows.append(base | info)
    write(INPUTS / "arm_index.csv", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("controls", "models", "compare"))
    parser.add_argument("--model", choices=list(jread(PROTOCOL)["roster"]))
    parser.add_argument("--force-score", action="store_true")
    args = parser.parse_args()
    for path in (INPUTS, CHECKS, TABLES, TMP):
        path.mkdir(parents=True, exist_ok=True)
    os.environ.update({key: str(TMP) for key in ("TMP", "TEMP", "TMPDIR")})
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    samples = metadata()
    if args.stage == "controls":
        write_identity(samples)
        verify_controls(samples)
        write_arm_index(samples)
        return
    replay = jread(CHECKS / "control_replay.json")
    assert replay["status"] == "PASS" and replay["protocol_sha256"] == sha(PROTOCOL)
    assert replay["dmso_reproduction_sha256"] == sha(TABLES / "dmso_reproduction.csv")
    if args.stage == "models":
        for model in ([args.model] if args.model else jread(PROTOCOL)["roster"]):
            build_model(model, samples, args.force_score)
            write_arm_index(samples)
    else:
        write_arm_index(samples)
        launch_r(BRANCH / "compare.R", [], CHECKS / "comparison_R.log")
        print("PAIRED_TABLES_FINISHED", flush=True)


if __name__ == "__main__":
    main()
