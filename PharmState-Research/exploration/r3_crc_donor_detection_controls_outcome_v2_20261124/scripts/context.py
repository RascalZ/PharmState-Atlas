"""Paths for the CRC-only outcome version. All writes are rooted in this new directory."""
import os
from pathlib import Path
import sys
import json

ROOT=Path(__file__).resolve().parents[1]
EXP=ROOT.parent
REPAIR=EXP.parent
PROJECT=REPAIR.parent
V1=EXP/"r3_crc_donor_detection_controls_20261124"
OLD=EXP/"r3_irinotecan_matched_signature_controls_20261123"
R2=EXP/"group_round2_matched_control_20261123"
SIX=EXP/"group_round3_matched_support_20261123"
RAW=EXP/"r3_crc_and_manuscript_20261120/inputs/scoring"
M1=EXP/"cross_cancer_state_refinement_20261110/support_lib.R"
GENES=EXP/"cross_cancer_state_refinement_20261110/metadata/fixed_program_gene_sets.json"
STUDY="GSE294559"
Y="cycle_program__common_raw4_remove_all11"
VERSION="CRC-DD-R3-v2.0"
TAB=ROOT/"tables"
CHECK=ROOT/"checks"
UNITS=[f"GSE294559_P{i:03d}" for i in range(1,10)]
IDS=[f"C{i:03d}" for i in range(1,200)]
sys.path.insert(0,str(V1/"scripts"))
from common import read,write,save,sha,record,verify,now,load,functions
import numpy as np
import pandas as pd

def scores(bank,unit):
    if bank=="REAL":
        return OLD/"scores/real"/unit
    assert bank in ("A","B")
    return V1/"cache"/bank/"scores/controls"/unit

def ids(bank):
    return ["REAL"] if bank=="REAL" else [bank+"_"+i for i in IDS]

def local_event(stage, detail, skills=()):
    path=CHECK/"activity.jsonl"
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists() and any(json.loads(row)["stage"]==stage for row in path.read_text(encoding="utf-8").splitlines()):
        return
    with path.open("a",encoding="utf-8") as f:
        f.write(json.dumps(dict(time_beijing=now(),stage=stage,detail=detail,
            skills=[record(PROJECT/".agents/skills"/s/"SKILL.md") for s in skills],
            scope="Local record for this thread, outside the registered supervision roster."),ensure_ascii=False)+"\n")

def safe_source(path):
    return Path(path).resolve().relative_to(REPAIR).as_posix()

def verify_scientific_inputs(plan):
    """Separate frozen numerical inputs from observations of the live manuscript."""
    manuscript=REPAIR/"manuscript/r1_r4_integrated_20261123"
    references={manuscript/f for f in ("R1–R4_Results_中文工作稿.md","主图与补充材料.md",
                 "figures/Fig1_irinotecan_R3.pdf","figures/Fig1_irinotecan_R3.png")}
    observations=[]; scientific=[]
    for rec in plan["fixed_inputs"]:
        path=PROJECT/rec["path"]
        if path not in references:
            scientific.append(rec)
            continue
        present=path.is_file()
        current=record(path) if present else {}
        observations.append(dict(path=rec["path"],observed_at_beijing=now(),frozen_sha256=rec["sha256"],
            observed_sha256=current.get("sha256"),frozen_bytes=rec["bytes"],observed_bytes=current.get("bytes"),
            unchanged=rec==current,role="read-only manuscript reference; not an input to the numerical comparison"))
    assert len(observations)==4
    verify(scientific)
    write(CHECK/"manuscript_reference_observations.csv",observations)
    return len(scientific),observations
