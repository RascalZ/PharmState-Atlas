"""Task-local paths and provenance utilities for the CRC R3 author review."""
from datetime import datetime, timedelta, timezone
import hashlib
import json
import os
from pathlib import Path
import sys

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "RCPP_PARALLEL_NUM_THREADS", "R_DATATABLE_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import pandas as pd

TASK = Path(__file__).resolve().parents[1]
EXP = TASK.parent
REPAIR = EXP.parent
PROJECT = REPAIR.parent
HANDOFF = REPAIR/"progress/r3_nonpancreatic_handoff_20261120"
BASE = EXP/"database_research_6h_20261120"
PRIOR = EXP/"database_research_24h_20261119"
REFINE = EXP/"cross_cancer_state_refinement_20261110"
PILOT = EXP/"cross_cancer_state_pilot_20261109"
IND = EXP/"cross_cancer_independent_validation_20261110"
REVISED = EXP/"cross_study_GSE297148_rights_histology_20261116/revised"
COLOW = EXP/"pdac_oxaliplatin_cooccurrence_20261113"
TABLE = TASK/"tables"
CHECK = TASK/"checks"
INPUT = TASK/"inputs"
PUBLIC = INPUT/"public"
R = Path("D:/Env/R-4.4.0/bin/Rscript.exe")
PAPER = "https://doi.org/10.1002/ijc.70103"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294559"
INDEX = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294559/suppl/"
PDAC,GBM,HCMI,CRC = "Krieger2021_PDAC","GSE173278","GSE297148","GSE294559"
STUDIES = (PDAC,GBM,HCMI,"GSE185214","GSE214295",CRC)
STUDY_DISPLAY = {
    PDAC: ("Krieger PDAC PDO","胰腺导管腺癌来源上皮 PDO","cell"),
    GBM: ("GSE173278 GBM PDE","GBM 一代 Matrigel PDE，有外源 EGF/FGF","cell"),
    HCMI: ("GSE297148 HCMI PDO","胰腺腺癌相关 PDO，0110 为腺癌 NOS（8140/3）","nucleus"),
    "GSE185214": ("GSE185214 GBM GBO","GBM 悬浮 GBO，0 天 CAR-T 未处理对照","cell"),
    "GSE214295": ("GSE214295 mixed PDO",
                  "胰胆管混合来源 PDO（2 位胰腺导管腺癌〔PDAC〕、1 位胆管癌，逐 PDO 组织学待核）","cell"),
    CRC: ("GSE294559 CRC T-PDO","结直肠癌肿瘤来源 PDO，扩增后分化培养四天","nucleus"),
    "GSE141946": ("GSE141946 GBM GBO","GBM 悬浮 GBO，无外源 EGF/FGF","cell"),
    "GSE202263": ("GSE202263 HGSC PDO","HGSC 上皮 PDO，使用作者标记肿瘤细胞子集","cell"),
    "GSE120065": ("GSE120065 CRC organoid","结直肠癌类器官，项目登记 TPM 子集","cell"),
}
CONFIG = TASK/"protocol.json"
VERSION,REDUCED = "common_raw4","common_raw4_remove_all11"
METHODS = ("ucell_signed","bcs")
CN = timezone(timedelta(hours=8))


def now():
    return datetime.now(CN).isoformat(timespec="seconds")


def loc(p):
    return Path(p).resolve().relative_to(PROJECT).as_posix()


def relative(p):
    return Path(os.path.relpath(p,TASK)).as_posix()


def read(p, **kwargs):
    return pd.read_csv(p, encoding="utf-8-sig", float_precision="round_trip", **kwargs)


def load(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))


def sha(p):
    with Path(p).open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def write(p, rows):
    p.parent.mkdir(exist_ok=True,parents=True)
    part = p.with_suffix(p.suffix+".part")
    f = rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
    f.to_csv(part,index=False,encoding="utf-8",lineterminator="\n")
    part.replace(p)


def save(p, obj):
    p.parent.mkdir(exist_ok=True,parents=True)
    part = p.with_suffix(p.suffix+".part")
    part.write_text(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2)+"\n",encoding="utf-8")
    part.replace(p)


def attestation(paths):
    return [{"path":loc(p),"bytes":p.stat().st_size,"sha256":sha(p)} for p in paths]


def check_attestation(rows):
    for row in rows:
        p = PROJECT/row["path"]
        if not p.is_file() or p.stat().st_size!=row["bytes"] or sha(p)!=row["sha256"]:
            raise ValueError(f"Input differs from scope receipt: {row['path']}")


def frozen():
    receipt = load(CHECK/"freeze.json")
    assert receipt["protocol_sha256"]==sha(CONFIG)
    check_attestation(receipt["files"])
    assert sha(INPUT/"candidate_roster.csv")==receipt["roster_sha256"]
    return load(CONFIG)


def event(stage, kind, summary, skills=()):
    record = {"time_beijing": now(),"stage":stage,"event":kind,"summary":summary,
              "thread_id":os.environ.get("CODEX_THREAD_ID"),
              "skill_files":[f".agents/skills/{s}/SKILL.md" for s in skills],
              "record_scope":"local, this execution chat is outside the project registry"}
    CHECK.mkdir(exist_ok=True,parents=True)
    with (CHECK/"activity.jsonl").open("a",encoding="utf-8") as f:
        f.write(json.dumps(record,ensure_ascii=False)+"\n")
