from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "RCPP_PARALLEL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import pandas as pd

TASK = Path(__file__).resolve().parents[1]
EXP = TASK.parent
REPAIR = EXP.parent
PROJECT = REPAIR.parent
PILOT = EXP / "cross_cancer_state_pilot_20261109"
REFINE = EXP / "cross_cancer_state_refinement_20261110"
IND = EXP / "cross_cancer_independent_validation_20261110"
IVER = IND / "results_20261113"
COLOW = EXP / "pdac_oxaliplatin_cooccurrence_20261113"
BINARY = EXP / "cross_study_results_synthesis_20261116"
LATEST = EXP / "cross_study_GSE297148_rights_histology_20261116"
HIST = EXP / "pdac_r4_source_matched_controls_20261106"
HANDOFF = REPAIR / "progress" / "database_research_24h_handoff_20261119"
TABLE = TASK / "tables"
CHECK = TASK / "checks"
PLAN = json.loads((TASK / "方案_冻结.json").read_text(encoding="utf-8-sig"))
SIG = PLAN["r3"]["signatures"]
METHODS = PLAN["r3"]["methods"]
VERSION = "common_raw4"
REDUCED = VERSION + "_remove_all11"
OX = "sig-21426"
GBM = "GSE185214"
HCMI = "GSE297148"
PDAC = "Krieger2021_PDAC"

def read(path, **kwargs):
    return pd.read_csv(path, encoding="utf-8-sig", **kwargs)

def diskpath(path):
    path = Path(path)
    try:
        return path.resolve().relative_to(PROJECT).as_posix()
    except ValueError:
        return str(path.resolve())

def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def now():
    return datetime.now(timezone.utc).isoformat()

def jread(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def jwrite(path, data):
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)

def write(name, rows, directory=TABLE):
    df = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)
    path = directory / name
    tmp = path.with_suffix(path.suffix + ".part")
    df.to_csv(tmp, index=False, encoding="utf-8", lineterminator="\n")
    tmp.replace(path)
    return path

class Sources:
    def __init__(self):
        self.records = {}

    def add(self, path, role, expected=None):
        p = Path(path)
        loc = diskpath(p)
        if loc not in self.records:
            self.records[loc] = {
                "path": loc, "role": role, "bytes": p.stat().st_size, "sha256": sha(p)
            }
        if expected and self.records[loc]["sha256"] != expected:
            raise ValueError(f"Input hash conflict: {loc}")
        return loc

    def save(self, name):
        write(name, self.records.values(), CHECK)

def signs(values):
    v = pd.to_numeric(values, errors="coerce").dropna()
    return {
        "n_estimable": int(len(v)),
        "n_positive": int((v > 0).sum()),
        "n_negative": int((v < 0).sum()),
        "n_zero": int((v == 0).sum()),
        "mean": v.mean(),
        "min": v.min(),
        "max": v.max(),
    }
