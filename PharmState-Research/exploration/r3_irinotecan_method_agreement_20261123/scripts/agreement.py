"""Paths, pinned analysis scope, stable tables, and project-local step receipts."""
import hashlib
import json
import os
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
EXP=ROOT.parent
REPAIR=EXP.parent
PROJECT=REPAIR.parent
CYCLE=EXP/"r3_cycle_overlap_and_controls_20261120"
CRC=EXP/"r3_crc_and_manuscript_20261120"
MULTI=EXP/"r3_irinotecan_crc_multiome_20261120"
TYPES=EXP/"r3_crc_irinotecan_celltypes_20261123"
REFINE=EXP/"cross_cancer_state_refinement_20261110"
IND=EXP/"cross_cancer_independent_validation_20261110"
HAND=REPAIR/"progress/r3_manuscript_and_method_agreement_handoff_20261123/长程执行指令.md"
SOURCE_DB=TYPES/"database/ODRP_r3_crc_irinotecan_celltypes.sqlite"
DB=ROOT/"database/ODRP_irinotecan_method_agreement.sqlite"
TAB=ROOT/"tables"
IN=ROOT/"inputs"
CHK=ROOT/"checks"
SUP=ROOT/"support"
FIG=ROOT/"figures"
MS=ROOT/"manuscript"
V1=MS/"v1"
ROSTER=CYCLE/"inputs/unit_roster.csv"
UNIT=CYCLE/"tables/r3_cycle_unit_pairs.csv"
DONOR=CYCLE/"tables/r3_cycle_donor_pairs.csv"
MEMB=CRC/"tables/r3_unit_membership.csv"
TBL_A=MULTI/"tables/A_donor_effects.csv"
TBL_B=MULTI/"tables/B_paired_donor_effects.csv"
MODEL_LIB=REFINE/"support_lib.R"
SIG="sig-20898"
METHODS=("ucell_signed","bcs")
COMPS=("both","ucell_only","bcs_only")
LABS=("pred_S","middle","pred_R","boundary_tie","unclassifiable","not_scored")
VERSION="common_raw4_remove_all11"
FULL="common_raw4"
STUDIES=("Krieger2021_PDAC","GSE173278","GSE297148","GSE185214","GSE214295","GSE294559")
NAMES=("Krieger 胰腺 PDO","GSE173278 胶质母细胞瘤外植体","GSE297148 HCMI 胰腺 PDO","GSE185214 胶质母细胞瘤类器官","GSE214295 胰胆管混合 PDO","GSE294559 结直肠肿瘤 PDO")
DISP=dict(zip(STUDIES,NAMES))
UKEY=["dataset_id","donor_id","unit_id"]
DKEY=["dataset_id","donor_id"]
SEED=208982026

# Reuse the checked last-task serializers. They take explicit paths and do not write to the parent.
sys.path.append(str(TYPES/"scripts"))
from common import read,write,save,load,sha,now

def rel(p):
    return Path(os.path.relpath(p,ROOT)).as_posix()

def loc(p):
    return Path(p).resolve().relative_to(PROJECT).as_posix()

def receipt(p):
    p=Path(p).resolve()
    return {"source":loc(p),"sha256":sha(p),"bytes":p.stat().st_size}

def require(records):
    for z in records:
        p=PROJECT/z["source"]
        if not p.exists() or p.stat().st_size!=z["bytes"] or sha(p)!=z["sha256"]:
            raise ValueError("Changed source: "+z["source"])

def folders():
    for p in (TAB,IN,CHK,SUP,FIG,MS,V1,ROOT/"queries",ROOT/"logs",ROOT/"database"):
        p.mkdir(parents=True,exist_ok=True)

def event(stage,detail,skills):
    with (CHK/"activity.jsonl").open("a",encoding="utf-8") as h:
        item={"time_beijing":now(),"stage":stage,"detail":detail,"actual_skills":[receipt(PROJECT/".agents/skills"/v/"SKILL.md") for v in skills],
              "record_scope":"task-local; current chat is outside project supervision registry"}
        h.write(json.dumps(item,ensure_ascii=False)+"\n")

def md(file,text):
    file.write_text(text.strip()+"\n",encoding="utf-8")

def selected(path):
    table=read(path)
    return table.loc[table.signature_id.eq(SIG)].copy()

def signed(num,digits=4):
    if pd.isna(num): return "HOLD"
    return f"{num:+.{digits}f}".replace("-","−")
