"""Paths and read-only source contracts for the RNA/ATAC follow-up."""
from pathlib import Path
import json
import os
import sys

TASK = Path(__file__).resolve().parents[1]
EXP = TASK.parent
CRC_TASK = EXP/"r3_crc_and_manuscript_20261120"
PREVIOUS = EXP/"r3_cycle_overlap_and_controls_20261120"
sys.path.insert(0,str(CRC_TASK/"scripts"))
from context import (read, write, load, save, loc, sha, attestation, check_attestation, now,
                     np, pd, PROJECT, REPAIR, PRIOR, REFINE, PILOT, IND, R, VERSION, REDUCED, METHODS)

HANDOFF = REPAIR/"progress/r3_irinotecan_multiome_24h_handoff_20261120"
INDEX = HANDOFF/"输入索引.json"
INSTRUCTIONS = HANDOFF/"24小时执行指令.md"
PROTOCOL = TASK/"protocol.json"
INPUT = TASK/"inputs"
PUBLIC = INPUT/"public"
TABLE = TASK/"tables"
CHECK = TASK/"checks"
LOG = TASK/"logs"
SUPPORT = TASK/"support"
R_LIB = TASK/"runtime/r_lib"
SOFT = CRC_TASK/"inputs/public/GSE294559_family.soft.gz"
MANIFEST = INPUT/"roster.csv"
ASSIGNED = TABLE/"author_sample_identity.csv"
SIGID = "sig-20898"
OLD_DONOR = PREVIOUS/"tables/r3_cycle_donor_pairs.csv"
OLD_DB = PREVIOUS/"database/ODRP_r3_cycle_overlap.sqlite"


def rel(p):
    return Path(os.path.relpath(p,TASK)).as_posix()


def event(step,state,detail,skills=()):
    CHECK.mkdir(exist_ok=True,parents=True)
    registry = load(REPAIR/"supervision/registry.json")
    enrolled = os.environ.get("CODEX_THREAD_ID") in {x["thread_id"] for x in registry["allowed_threads"]}
    data = {"time_beijing":now(),"step":step,"state":state,"detail":detail,
            "skill_files":attestation([PROJECT/".agents/skills"/s/"SKILL.md" for s in skills]),
            "scope":"local task log; current chat outside project registry" if not enrolled else "local task log"}
    with (CHECK/"activity.jsonl").open("a",encoding="utf-8") as out:
        out.write(json.dumps(data,ensure_ascii=False)+"\n")


def frozen():
    r = load(CHECK/"freeze.json")
    assert sha(PROTOCOL)==r["protocol_sha256"] and sha(MANIFEST)==r["roster_sha256"]
    check_attestation(r["sources"])
    return load(PROTOCOL)


def ordered_roster():
    z = read(MANIFEST)
    assert z.donor.tolist()==[f"P{i:03d}" for i in range(1,10)]
    return z


def download_receipt(name):
    return CHECK/"downloads"/(name+".json")


def assess_download(name):
    p = PUBLIC/name
    rec = download_receipt(name)
    if not rec.exists():
        return False,"download_receipt_missing"
    z = load(rec)
    if z["status"]!="PASS":
        return False,str(z.get("reason") or "download_HOLD")
    if not p.exists() or p.stat().st_size!=z["bytes"] or sha(p)!=z["sha256"]:
        return False,"download_size_sha_mismatch"
    return True,""
