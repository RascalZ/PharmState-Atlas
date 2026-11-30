"""Shared paths and reproducibility checks for the R3 comparison."""
import os
from pathlib import Path
import sys

TASK = Path(__file__).resolve().parents[1]
EXP = TASK.parent
SNAPSHOT = EXP/"r3_crc_and_manuscript_20261120"
sys.path.insert(0,str(SNAPSHOT/"scripts"))
from context import (read, write, load, save, loc, sha, attestation, check_attestation, now,
                     np, pd, PROJECT, REPAIR, PRIOR, REFINE, PILOT, IND, BASE, R, PDAC,
                     GBM, HCMI, CRC, STUDIES, STUDY_DISPLAY, VERSION, REDUCED, METHODS)

HANDOFF = REPAIR/"progress/r3_cycle_overlap_handoff_20261120/下一轮执行指令.md"
PROTOCOL = TASK/"protocol.json"
TABLE = TASK/"tables"
CHECK = TASK/"checks"
INPUT = TASK/"inputs"
FIG = TASK/"figures"
PAPER = TASK/"manuscript"
ARCHIVE_UNITS = SNAPSHOT/"tables/r3_unit_evidence.csv"
ARCHIVE_DONORS = SNAPSHOT/"tables/r3_donor_total.csv"
ARCHIVE_DB = SNAPSHOT/"database/ODRP_crc_author_review.sqlite"
GS = REFINE/"metadata/fixed_program_gene_sets.json"
SIG = PILOT/"assets/drug_signatures.json"
MODEL_LIB = REFINE/"support_lib.R"
ROSTER = INPUT/"unit_roster.csv"
CRC_QUAL = SNAPSHOT/"tables/crc_input_qualification.csv"
CRC_SCORED = SNAPSHOT/"inputs/crc_scored_units.csv"
REPLAY = (PDAC,GBM)
KEY = ["dataset_id","unit_id","donor_id","signature_id","method"]
UKEY = KEY[:3]
DKEY = ["dataset_id","donor_id","signature_id","method"]
SKEY = ["dataset_id","signature_id","method"]
HIST_MISSING = "ARCHIVE_M1_NOT_FIT"


def rel(path):
    return Path(os.path.relpath(path,TASK)).as_posix()


def event(stage,result,detail,skills=()):
    import json
    registry = load(REPAIR/"supervision/registry.json")
    registered = os.environ.get("CODEX_THREAD_ID") in {x["thread_id"] for x in registry["allowed_threads"]}
    skill_files = [PROJECT/".agents/skills"/name/"SKILL.md" for name in skills]
    payload = {"time_beijing":now(),"step":stage,"result":result,"detail":detail,
               "skill_sources":attestation(skill_files),"chat_enrolled":registered,
               "record_scope":"task-local; registry does not cover this chat" if not registered else "task-local"}
    CHECK.mkdir(parents=True,exist_ok=True)
    with (CHECK/"activity.jsonl").open("a",encoding="utf-8") as f:
        f.write(json.dumps(payload,ensure_ascii=False)+"\n")


def frozen():
    receipt = load(CHECK/"freeze.json")
    assert sha(PROTOCOL)==receipt["protocol_sha256"] and sha(ROSTER)==receipt["roster_sha256"]
    check_attestation(receipt["files"])
    return load(PROTOCOL)


def gene_sets():
    programs = load(GS)["cycle_program"]
    s = load(SIG)
    union = {g for x in s for a in ("up","down") for g in x[a]}
    full,reduced = [programs[v] for v in (VERSION,REDUCED)]
    removed = set(full)&union
    assert len(s)==11 and len(set(full))==len(full)==312 and len(set(reduced))==len(reduced)==164
    assert len(removed)==148 and set(full)-union==set(reduced)
    return full,reduced,removed,union,s
