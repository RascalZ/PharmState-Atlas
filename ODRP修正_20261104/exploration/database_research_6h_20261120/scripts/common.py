from datetime import datetime, timedelta, timezone
import hashlib
import json
import os
from pathlib import Path
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "RCPP_PARALLEL_NUM_THREADS", "R_DATATABLE_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import pandas as pd

TASK = Path(__file__).resolve().parents[1]
EXP = TASK.parent
REPAIR = EXP.parent
PROJECT = REPAIR.parent
PRIOR = EXP / "database_research_24h_20261119"
PILOT = EXP / "cross_cancer_state_pilot_20261109"
REFINE = EXP / "cross_cancer_state_refinement_20261110"
IND = EXP / "cross_cancer_independent_validation_20261110"
COLOW = EXP / "pdac_oxaliplatin_cooccurrence_20261113"
SYNTH = EXP / "cross_study_results_synthesis_20261116"
REVISED = EXP / "cross_study_GSE297148_rights_histology_20261116" / "revised"
HANDOFF = REPAIR / "progress/database_research_6h_handoff_20261120"
TABLE = TASK / "tables"
CHECK = TASK / "checks"
INPUT = TASK / "inputs"
R = Path("D:/Env/R-4.4.0/bin/Rscript.exe")
METHODS = ("ucell_signed", "bcs")
VERSIONS = ("common_raw4", "common_raw4_remove_all11")
PDAC, GBM, HCMI = "Krieger2021_PDAC", "GSE173278", "GSE297148"
OX, FU = "sig-21426", "sig-21120"
FULL, SENS = "fixed_full", "apoptosis_remove_GPX1_158"
PROGRAMS = ("EMT_program", "hypoxia_program", "apoptosis_program")
PLAN_PATH = TASK / "protocol.json"
CN = timezone(timedelta(hours=8))


def now():
    return datetime.now(CN).isoformat(timespec="seconds")


def read(path, **kwargs):
    return pd.read_csv(path, encoding="utf-8-sig", float_precision="round_trip", **kwargs)


def jread(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def loc(path):
    return Path(path).resolve().relative_to(PROJECT).as_posix()


def task_rel(path):
    return Path(os.path.relpath(path, TASK)).as_posix()


def jwrite(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                   encoding="utf-8")
    tmp.replace(path)


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    frame = data if isinstance(data, pd.DataFrame) else pd.DataFrame(data)
    frame.to_csv(tmp, index=False, encoding="utf-8", lineterminator="\n")
    tmp.replace(path)


class SourceAudit:
    def __init__(self):
        self.records = {}

    def pin(self, p, role, expected=None):
        key = loc(p)
        if key not in self.records:
            self.records[key] = {"path": key, "role": role, "bytes": p.stat().st_size, "sha256": sha(p)}
        if expected and self.records[key]["sha256"] != str(expected).lower():
            raise ValueError(f"SHA-256 mismatch against archived receipt: {key}")
        return self.records[key]["sha256"]

    def save(self, path):
        rows = pd.DataFrame(self.records.values()).sort_values("path")
        if path.exists():
            previous = read(path)
            # The role text can improve without changing the frozen inputs.
            key = ["path", "bytes", "sha256"]
            pd.testing.assert_frame_equal(previous[key], rows[key].reset_index(drop=True))
        else:
            write(path, rows)


def verify_manifest(path):
    for row in read(path).itertuples(index=False):
        p = PROJECT / row.path
        if p.stat().st_size != row.bytes or sha(p) != row.sha256:
            raise ValueError(f"Frozen input changed: {row.path}")


def validate_freeze():
    receipt = jread(CHECK / "freeze.json")
    if sha(PLAN_PATH) != receipt["protocol_sha256"]:
        raise ValueError("Frozen protocol changed")
    verify_manifest(CHECK / "core_input_hashes.csv")
    return jread(PLAN_PATH)


def direction(value):
    if pd.isna(value):
        return "HOLD"
    return ("positive" if value > 0 else "negative") if value else "zero"


def log_event(stage, event, evidence, skills=()):
    rows = {
        "time_beijing": now(), "stage": stage, "event": event, "evidence": evidence,
        "thread_id": os.environ.get("CODEX_THREAD_ID"), "registration": "local addendum record",
        "skills": [{"path": loc(PROJECT / ".agents/skills" / name / "SKILL.md"),
                    "sha256": sha(PROJECT / ".agents/skills" / name / "SKILL.md")} for name in skills],
    }
    CHECK.mkdir(exist_ok=True)
    with (CHECK / "activity.jsonl").open("a", encoding="utf-8") as f:
        f.write(json.dumps(rows, ensure_ascii=False) + "\n")
