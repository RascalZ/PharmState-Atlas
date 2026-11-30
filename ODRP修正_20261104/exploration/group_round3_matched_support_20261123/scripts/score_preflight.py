"""Bind the six reserved lists and RNA depth to the read-only frozen scoring functions."""

import ast
from datetime import datetime, timedelta, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import pandas as pd
from scipy import sparse

TASK = Path(__file__).resolve().parents[1]
REPAIR = TASK.parents[1]
PROJECT = REPAIR.parent
EXP = TASK.parent
OLD = EXP / "r3_irinotecan_matched_signature_controls_20261123"
ROUND2 = EXP / "group_round2_matched_control_20261123"
CRC = EXP / "r3_crc_and_manuscript_20261120/inputs/scoring"
CACHE = OLD / "cache"
IN, CHK, TAB = TASK / "inputs", TASK / "checks", TASK / "tables"
PROTOCOL = TASK / "protocol.json"
SELECTED = IN / "selected_six.json"
SELECTION = TASK / "selection_freeze.json"
GATE = CHK / "GSE294559_bank.json"
STUDY = "GSE294559"
UNITS = [f"GSE294559_P{i:03d}" for i in range(1, 10)]
RAW = ("cells.txt", "genes.txt", "p.bin", "i.bin", "x.bin", "matrix.json")
RANK = ("rank_p.bin", "rank_i.bin", "rank_deficit2.bin", "rank.json")
SCORE = OLD / "scripts/score.py"
STUDY_SCRIPT = OLD / "scripts/study.py"
GROUP = EXP / "cross_cancer_independent_validation_20261110/score_formulas.py"
SUPPORT = EXP / "cross_cancer_state_refinement_20261110/support_lib.R"
COMMON = EXP / "r3_crc_irinotecan_celltypes_20261123/scripts/common.py"
AUTHOR = REPAIR / "eligibility/signature_scoring_review_20261105"
SKILL = PROJECT / ".agents/skills/statistical-analysis"
SCORE_NAMES = {"not_scored": 0, "middle": 1, "boundary_tie": 2, "pred_R": 3, "pred_S": 4, "unclassifiable": 5}


def legacy_inputs():
    return [
        REPAIR / "current_repair_release.json", REPAIR / "cohort/eligibility_errata_20261104.json",
        SKILL / "SKILL.md", SKILL / "references/assumptions_and_diagnostics.md",
        SCORE, STUDY_SCRIPT, GROUP, SUPPORT, COMMON, OLD / "scripts/official_fixture.R",
        OLD / "scripts/ranks.R", OLD / "scripts/independent.R",
        AUTHOR / "source_manifest.json",
        *(AUTHOR / "sources" / name for name in ("beyondcell_DESCRIPTION", "beyondcell_R_objects.R", "beyondcell_Score.R")),
        *(ROUND2 / "controls" / f"crc_donor_detection_{bank}" / "all_sets.json" for bank in ("A", "B")),
        OLD / "controls/study_GSE294559/mask_unit_order.csv",
        *(CRC / unit / name for unit in UNITS for name in RAW),
        *(CACHE / unit / name for unit in UNITS for name in (*RANK, "profile.json")),
    ]


def install_guard():
    allowed = set(legacy_inputs())
    accessed = set()
    write_flags = os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_APPEND | os.O_TRUNC
    def audit(event, args):
        if event != "open" or isinstance(args[0], int):
            return
        p = Path(os.path.abspath(os.fsdecode(args[0])))
        if not p.is_relative_to(PROJECT) or p.is_relative_to(Path(sys.prefix)) or p.is_relative_to(TASK):
            return
        if p not in allowed or args[2] & write_flags:
            raise PermissionError(f"File access outside endpoint-blind preflight: {p}")
        accessed.add(p)
    sys.addaudithook(audit)
    return accessed


ACCESSED = install_guard()


def functions(path, names, env):
    nodes = [node for node in ast.parse(path.read_text(encoding="utf-8-sig")).body
             if isinstance(node, ast.FunctionDef) and node.name in names]
    assert len(nodes) == len(names)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), "exec"), env)
    return env


helpers = functions(COMMON, {"save", "write", "read", "load", "sha", "now"},
    {"Path": Path, "pd": pd, "json": json, "hashlib": hashlib,
     "datetime": datetime, "timezone": timezone, "timedelta": timedelta})
save, write, read, load, sha, now = (helpers[k] for k in ("save", "write", "read", "load", "sha", "now"))


def receipt(path):
    return {"path": path.resolve().relative_to(PROJECT).as_posix(),
            "bytes": path.stat().st_size, "sha256": sha(path)}


def check_files(records):
    for record in records:
        assert receipt(PROJECT / record["path"]) == record, record["path"]


def folder(unit):
    return CRC / unit.unit_id


native = functions(STUDY_SCRIPT, {"rawinfo", "read_counts"}, {
    "folder": folder, "np": np, "load": load, "sparse": sparse})


def selected_sets():
    state = load(SELECTION)
    assert sha(SELECTED) == state["selected_json_sha256"]
    rows = load(SELECTED)
    assert [r["id"] for r in rows] == state["row_ids"]
    for bank in ("A", "B"):
        ref = state["source_bank_files"][bank]
        check_files([ref])
        old = load(PROJECT / ref["path"])[:3]
        assigned = [r for r in rows if r["bank"] == bank]
        assert [(r["source_id"], r["up"], r["down"]) for r in assigned] == [
            (r["id"], r["up"], r["down"]) for r in old]
    return rows


def accession_roster():
    state = load(SELECTION)
    roster = PROJECT / state["roster_source"]
    assert sha(roster) == state["roster_sha256"]
    assert read(roster).unit_id.tolist() == UNITS
    return state["roster"]


def depth_file(unit):
    return IN / "native_depth" / f"{unit}.csv.gz"


def prepare():
    if PROTOCOL.exists():
        plan = load(PROTOCOL)
        check_files(plan["frozen_external_inputs"] + plan["data_and_protocol_inputs"])
        print("PREPARED_INPUTS_VERIFIED", len(UNITS), flush=True)
        return
    assert not (TASK / "scores").exists()
    rows = selected_sets()
    units = accession_roster()
    policy = load(REPAIR / "current_repair_release.json")
    assert policy["scientific_method_gate"] == "HOLD_FOR_SCIENTIFIC_VALIDATION"
    assert policy["allowed_use"] == "algorithm_and_data_chain_diagnostics_only"
    assert not policy["allow_full_scientific_analysis"] and STUDY not in load(REPAIR / policy["active_eligibility_errata"])["overrides"]
    package = load(AUTHOR / "source_manifest.json")
    assert package["beyondcell_commit"] == "30d986a3353bc8c9d7c57d25d820ef683f1656a9"
    for file in ("beyondcell_R_objects.R", "beyondcell_Score.R", "beyondcell_DESCRIPTION"):
        row, = [r for r in package["files"] if r["file"] == file]
        assert sha(AUTHOR / "sources" / file) == row["sha256"]
    roster, mapping = [], []
    for entry in units:
        unit = entry["unit_id"]
        raw = CRC / unit
        profile = load(CACHE / unit / "profile.json")
        archived = {row["path"]: row for row in profile["source_files"]}
        check_files([archived[(raw / name).relative_to(PROJECT).as_posix()] for name in RAW])
        meta = load(raw / "matrix.json")
        n_gene, n_cell = meta["shape"]
        rank = load(CACHE / unit / "rank.json")
        assert rank["shape"] == meta["shape"] and rank["unit"] == unit
        assert (rank["UCell"], rank["ties"], rank["maxRank"]) == ("2.8.0", "average", 1500)
        u = SimpleNamespace(unit_id=unit, n_registered=n_cell)
        genes, cells, ptr, _ = native["rawinfo"](u)
        assert len(genes) == n_gene == profile["native_features"] and len(cells) == profile["n_cells"]
        assert ptr[0] == 0 and np.all(np.diff(ptr) >= 0)
        gene_lookup = set(genes)
        casefold = {}
        for g in genes:
            casefold.setdefault(g.lower(), []).append(g)
        for s in rows:
            for arm, expected in (("up", 246), ("down", 244)):
                mapped = [g for g in s[arm] if g in gene_lookup]
                lower_matches = [hit for g in s[arm] for hit in casefold.get(g.lower(), ())]
                assert lower_matches == mapped and len(mapped) == expected
                mapping.append({"unit_id": unit, "set_id": s["id"], "arm": arm, "planned":250,
                                "n_mapped":len(mapped), "author_case_fold_matches_native":True,
                                "ordered_mapped_genes_sha256":hashlib.sha256("\n".join(mapped).encode()).hexdigest()})
        totals = np.zeros(n_cell, dtype=np.int64)
        for a, z, mat in native["read_counts"](u, 192):
            assert np.all(np.isfinite(mat.data)) and np.all(mat.data > 0) and np.all(mat.data == np.floor(mat.data))
            values = np.asarray(mat.sum(axis=0)).ravel()
            totals[a:z] = values.astype(np.int64)
            assert np.array_equal(values, totals[a:z])
        assert (totals > 0).all() and int(totals.sum()) == meta["total_UMI"] == profile["total_UMI"]
        write(depth_file(unit), pd.DataFrame({"cell_id": cells, "n_counts": totals,
                "D": np.log1p(totals.astype(float))}), gz=True)
        roster.append(dict(dataset_id=STUDY, donor_id=entry["donor_id"], unit_id=unit, source_id=unit,
            n_registered=n_cell, n_features=n_gene, total_UMI=int(totals.sum()),
            raw_rel=os.path.relpath(raw, TASK).replace(os.sep,"/"),
            native_gene_sha256=sha(raw / "genes.txt"), native_cell_sha256=sha(raw / "cells.txt")))
    write(IN / "units.csv", roster)
    write(CHK / "native_gene_mapping.csv", mapping)
    save(GATE, {"scope": "Frozen technical six only", "selected_ids": [r["id"] for r in rows],
                "selection": receipt(SELECTED), "reservation": receipt(SELECTION)})
    technical_files = [TASK / "预检方案.md", SELECTION, SELECTED, IN / "units.csv", GATE,
                       CHK / "native_gene_mapping.csv", TASK / "scripts/freeze_selection.py",
                       Path(__file__).resolve(), *(depth_file(i) for i in UNITS)]
    save(PROTOCOL, {"time_beijing": now(), "selection_time": load(SELECTION)["frozen_at_beijing"],
        "task_id": "dd842fa953cb4029", "sets": [r["id"] for r in rows], "donors": UNITS,
        "total_unique_nuclei": sum(u["n_registered"] for u in roster), "planned_donor_set_rows": 54,
        "rules_file": receipt(TASK / "预检方案.md"), "author_commit": package["beyondcell_commit"],
        "UCell": "2.8.0", "beyondcell": "2.2.2", "sample_size_policy": "Six prespecified lists, no replacements.",
        "supported_status": "Outcome-blind depth and group design eligibility only.",
        "frozen_external_inputs": [receipt(p) for p in legacy_inputs()],
        "data_and_protocol_inputs": [receipt(p) for p in technical_files]})
    print("INPUTS_SEALED", len(roster), "donors", len(mapping), "gene arms", load(PROTOCOL)["total_unique_nuclei"], "nuclei", flush=True)


def scope_for_scoring():
    rows = selected_sets()
    env = {**helpers, **{k: native[k] for k in ("rawinfo", "read_counts")},
           "ROOT": TASK, "CACHE": CACHE, "CHK": CHK, "folder": folder, "np": np, "pd": pd,
           "io": io, "sparse": sparse, "CODE": SCORE_NAMES, "ack": receipt, "verify": check_files,
           "rel": lambda p: os.path.relpath(p, TASK).replace(os.sep, "/"),
           "case": lambda u: read(depth_file(u.unit_id), usecols=["cell_id", "n_counts"]),
           "getsets": lambda dataset, mode: rows if (dataset,mode)==(STUDY,"controls") else [],
           "PRIMARY": ("GSE294559","Krieger2021_PDAC")}
    functions(GROUP, {"classify"}, env)
    functions(STUDY_SCRIPT, {"check_axis"}, env)
    functions(SCORE, {"r_readback", "pd_readback", "original_arm", "group_code", "score_unit"}, env)
    return env


def score():
    plan = load(PROTOCOL)
    check_files(plan["data_and_protocol_inputs"])
    env = scope_for_scoring()
    frozen_readback = env["r_readback"]
    for unit in read(IN / "units.csv").itertuples(index=False):
        dest = TASK / "scores/controls" / unit.unit_id
        # Capture the complete unrounded UCell arm matrix at its existing serialization boundary.
        def capture(arms, parser):
            assert parser == "round_trip" and arms.shape == (12, unit.n_registered)
            arms.astype("<f8").tofile(dest / "ucell_raw_arms.bin")
            return frozen_readback(arms, parser)
        env["r_readback"] = capture
        env["score_unit"](unit, "controls")
        ck = load(dest / "score.json")
        assert ck["n_input"] == unit.n_registered and ck["n_sets"] == 6
        assert (dest / "set_ids.txt").read_text(encoding="utf-8").splitlines() == plan["sets"]
    save(CHK / "score_complete.json", {"time_beijing": now(), "protocol":receipt(PROTOCOL),
         "score_receipts": [receipt(TASK / "scores/controls" / u / "score.json") for u in UNITS],
         "external_reads": sorted(p.relative_to(PROJECT).as_posix() for p in ACCESSED),
         "executed": "Only six new controls, frozen score_unit, RNA-depth-only case adapter, raw arms captured."})


if __name__ == "__main__":
    stage = sys.argv[1]
    try:
        {"prepare": prepare, "score": score}[stage]()
    except Exception as err:
        save(CHK / f"{stage}_error_{now().replace(':','-')}.json", {"stage":stage,"error":repr(err),"time_beijing":now()})
        raise
