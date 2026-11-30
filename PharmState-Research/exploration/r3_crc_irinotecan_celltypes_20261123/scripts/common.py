"""Shared paths, source receipts and deterministic CSV output for the R3 cell-type analysis."""
from datetime import datetime, timezone, timedelta
import hashlib
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd

TASK = Path(__file__).resolve().parents[1]
EXP = TASK.parent
REPAIR = EXP.parent
PROJECT = REPAIR.parent
MULTIOME = EXP/"r3_irinotecan_crc_multiome_20261120"
CYCLE = EXP/"r3_cycle_overlap_and_controls_20261120"
CRC = EXP/"r3_crc_and_manuscript_20261120"
REFINE = EXP/"cross_cancer_state_refinement_20261110"
IND = EXP/"cross_cancer_independent_validation_20261110"
HANDOFF = REPAIR/"progress/r3_crc_celltype_handoff_20261123/长程执行指令.md"
IN = TASK/"inputs"
TAB = TASK/"tables"
CHECK = TASK/"checks"
SUPPORT = TASK/"support"
SIG = "sig-20898"
METHODS = ("ucell_signed","bcs")
VERSIONS = ("common_raw4_remove_all11","common_raw4")
R = Path("D:/Env/R-4.4.0/bin/Rscript.exe")
IDENTITY = MULTIOME/"tables/author_sample_identity.csv"
OLD_B = MULTIOME/"tables/B_paired_donor_effects.csv"
OLD_DB = MULTIOME/"database/ODRP_r3_irinotecan_multiome.sqlite"
SOFT = CRC/"inputs/public/GSE294559_family.soft.gz"

def now():
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")

def read(path, **opts):
    return pd.read_csv(path, encoding="utf-8-sig", float_precision="round_trip", **opts)

def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))

def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def project_path(path):
    return Path(path).resolve().relative_to(PROJECT).as_posix()

def relative(path):
    return Path(os.path.relpath(path,TASK)).as_posix()

def attest(path):
    p = Path(path).resolve()
    return {"path":project_path(p),"size":p.stat().st_size,"sha256":sha(p)}

def verify(assets):
    for r in assets:
        p = PROJECT/r["path"]
        if not p.is_file() or p.stat().st_size!=r["size"] or sha(p)!=r["sha256"]:
            raise RuntimeError("Changed checked input: "+r["path"])

def write(path, values, gz=False):
    p = Path(path)
    p.parent.mkdir(parents=True,exist_ok=True)
    temp = p.with_name(p.name+".writing")
    table = values if isinstance(values,pd.DataFrame) else pd.DataFrame(values)
    if gz:
        import gzip
        import io
        with temp.open("wb") as bio, gzip.GzipFile(filename="",fileobj=bio,mode="wb",mtime=0) as out:
            with io.TextIOWrapper(out,encoding="utf-8",newline="") as txt:
                table.to_csv(txt,index=False,lineterminator="\n")
    else:
        table.to_csv(temp,index=False,lineterminator="\n",encoding="utf-8")
    temp.replace(p)

def save(path, payload):
    p = Path(path)
    p.parent.mkdir(parents=True,exist_ok=True)
    temp = p.with_name(p.name+".writing")
    temp.write_text(json.dumps(payload,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    temp.replace(p)

def record(stage,state,detail,skills=()):
    entry = {"time_beijing":now(),"stage":stage,"state":state,"detail":detail,
             "skills":[attest(PROJECT/".agents/skills"/s/"SKILL.md") for s in skills],
             "scope":"project-local audit; cross-chat dispatch and delivery paused in project supervision"}
    with (CHECK/"activity.jsonl").open("a",encoding="utf-8") as f:
        f.write(json.dumps(entry,ensure_ascii=False)+"\n")

def fixed():
    q = load(CHECK/"protocol_freeze.json")
    verify(q["core"])
    verify(q["cases"])
    return q

def identity():
    a=read(IDENTITY)
    assert not a[["donor","tissue"]].duplicated().any()
    assert a.donor.nunique()==9 and len(a)==18 and set(a.tissue)=={"tumor","normal"}
    assert a.identity_status.eq("PASS").all()
    return a.sort_values(["tissue","donor"]).reset_index(drop=True)
