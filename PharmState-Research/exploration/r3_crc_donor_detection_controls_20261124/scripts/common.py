"""Local paths and source-checked I/O for the outcome-blind CRC supplement."""
import ast
import hashlib
import json
import os
from datetime import datetime, timedelta, timezone
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT.parent
REPAIR = EXP.parent
PROJECT = REPAIR.parent
OLD = EXP / "r3_irinotecan_matched_signature_controls_20261123"
BANKS = EXP / "group_round2_matched_control_20261123"
SIX = EXP / "group_round3_matched_support_20261123"
RAW = EXP / "r3_crc_and_manuscript_20261120/inputs/scoring"
CLASSIFY = EXP / "cross_cancer_independent_validation_20261110/score_formulas.py"
M1 = EXP / "cross_cancer_state_refinement_20261110/support_lib.R"
IDENTITY = EXP / "r3_irinotecan_crc_multiome_20261120/tables/author_sample_identity.csv"
STUDY = "GSE294559"
VERSION = "CRC-DD-R3-v1.0"
GATE = "HOLD_FOR_SCIENTIFIC_VALIDATION"
UNITS = [f"GSE294559_P{i:03d}" for i in range(1, 10)]
IDS = [f"C{i:03d}" for i in range(1, 200)]
STATUS = "NOT_RUN_SCIENTIFIC_HOLD"

def now():
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")

def read(path, **options):
    return pd.read_csv(path, encoding="utf-8-sig", float_precision="round_trip", **options)

def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))

def save(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".writing")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)

def write(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".writing")
    pd.DataFrame(obj).to_csv(tmp, index=False, encoding="utf-8", lineterminator="\n")
    tmp.replace(path)

def sha(path):
    with Path(path).open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()

def record(path):
    path = Path(path).resolve()
    return dict(path=path.relative_to(PROJECT).as_posix(), bytes=path.stat().st_size, sha256=sha(path))

def verify(records):
    for rec in records:
        if record(PROJECT / rec["path"]) != rec:
            raise ValueError("Source changed: " + rec["path"])

def bank_dir(bank):
    return BANKS / "controls" / ("crc_donor_detection_" + bank)

def cache(bank, unit):
    return ROOT / "cache" / bank / "scores/controls" / unit

def functions(path, names, namespace):
    nodes = [x for x in ast.parse(path.read_text(encoding="utf-8-sig")).body
             if isinstance(x, ast.FunctionDef) and x.name in names]
    assert len(nodes) == len(names)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), "exec"), namespace)
    return namespace

def event(stage, summary, skills):
    evidence = [record(PROJECT / ".agents/skills" / skill / "SKILL.md") for skill in skills]
    log = ROOT / "checks/activity.jsonl"
    log.parent.mkdir(exist_ok=True,parents=True)
    with log.open("a", encoding="utf-8") as f:
        f.write(json.dumps(dict(time=now(), stage=stage, summary=summary, skills=evidence,
                                scope="Local task log; this thread is outside the supervision registry."), ensure_ascii=False)+"\n")
