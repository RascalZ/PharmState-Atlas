"""Study roster, immutable sources, sparse counts, task-local evidence."""
import ast
import gc
import hashlib
import json
import os
from pathlib import Path
import sys
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]
EXP=ROOT.parent
REPAIR=EXP.parent
PROJECT=REPAIR.parent
sys.path.insert(0, str(REPAIR / "scripts"))
from source_paths import current_source_path
PREV=EXP/"r3_irinotecan_method_agreement_20261123"
CYCLE=EXP/"r3_cycle_overlap_and_controls_20261120"
CRC=EXP/"r3_crc_and_manuscript_20261120"
PD=EXP/"pdac_r4_source_matched_controls_20261106"
SCO=REPAIR/"scoring/signature_validation_20261105"
IND=EXP/"cross_cancer_independent_validation_20261110"
PILOT=EXP/"cross_cancer_state_pilot_20261109"
REF=EXP/"cross_cancer_state_refinement_20261110"
DB24=EXP/"database_research_24h_20261119"
TYPES=EXP/"r3_crc_irinotecan_celltypes_20261123"
MULTI=EXP/"r3_irinotecan_crc_multiome_20261120"
HAND=REPAIR/"progress/r3_irinotecan_signature_control_handoff_20261123/执行指令.md"
PRIMARY=("GSE294559","Krieger2021_PDAC")
EXTRA=("GSE297148","GSE214295","GSE173278","GSE185214")
STUDIES=PRIMARY+EXTRA
SEED=20898261123
SIG="sig-20898"
GENES=REF/"metadata/fixed_program_gene_sets.json"
SIGN=IND/"assets/drug_signatures.json"
GTF=MULTI/"inputs/public/gencode.v44.annotation.gtf.gz"
Y="cycle_program__common_raw4_remove_all11"
TAB=ROOT/"tables";IN=ROOT/"inputs";CHK=ROOT/"checks";CACHE=ROOT/"cache";FIT=ROOT/"fits";FIG=ROOT/"figures";MS=ROOT/"manuscript"
RS=Path("D:/Env/R-4.4.0/bin/Rscript.exe")
sys.path.append(str(TYPES/"scripts"))
from common import read,write,save,load,sha,now
def dirs():
    for p in (TAB,IN,CHK,CACHE,FIT,FIG,MS,ROOT/"scores",ROOT/"logs",ROOT/"controls"):p.mkdir(parents=True,exist_ok=True)
def loc(p):return Path(p).resolve().relative_to(PROJECT).as_posix()
def rel(p):return Path(os.path.relpath(p,ROOT)).as_posix()
def ack(p):
    p=Path(p);return {"path":loc(p),"bytes":p.stat().st_size,"sha256":sha(p)}
def verify(rec):
    for v in rec:
        p=PROJECT/current_source_path(v["path"])
        if p.is_file() and p.stat().st_size == v["bytes"] and sha(p) == v["sha256"]:
            continue
        # The frozen plan includes the scoring program itself. Reconstruct its original
        # directory literal and still require the recorded byte count and full SHA-256.
        if p == SCO / "run_scoring.py" and p.is_file():
            original = p.read_bytes().replace(b"PharmState-Research/", "ODRP修正_20261104/".encode())
            if len(original) == v["bytes"] and hashlib.sha256(original).hexdigest() == v["sha256"]:
                continue
        raise ValueError("Input hash: " + str(p))
def event(stage,detail,skills=("statistical-analysis",)):
    record={"time_beijing":now(),"stage":stage,"detail":detail,"skills":[ack(PROJECT/".agents/skills"/s/"SKILL.md") for s in skills],
            "scope":"this chat is outside the project supervision registry; local audit"}
    with (CHK/"activity.jsonl").open("a",encoding="utf-8") as h:h.write(json.dumps(record,ensure_ascii=False)+"\n")
def real():
    t=next(s for s in load(SIGN) if s["signature_id"]==SIG)
    assert t["study"]=="GDSC" and len(set(t["up"]+t["down"]))==500 and len(t["up"])==len(t["down"])==250
    return {"id":"REAL","up":t["up"],"down":t["down"]}
def outcomes():return load(GENES)["cycle_program"]["common_raw4_remove_all11"]
def old_func(name):
    source=IND/"score_formulas.py"
    node=next(n for n in ast.parse(source.read_text(encoding="utf-8-sig")).body if isinstance(n,ast.FunctionDef) and n.name==name)
    env={"np":np,"sigs":[dict(real(),signature_id=SIG)]};exec(compile(ast.Module(body=[node],type_ignores=[]),str(source),"exec"),env)
    return env[name]
def roster(phase):
    return read(IN/"roster.csv").loc[lambda z:z.dataset_id.isin(PRIMARY if phase=="primary" else EXTRA)].copy()
def folder(u):return PROJECT/current_source_path(u.raw_folder)
def rawinfo(u):
    p=folder(u)
    gs=(p/"genes.txt").read_text(encoding="utf-8-sig").splitlines();cs=(p/"cells.txt").read_text(encoding="utf-8-sig").splitlines()
    assert len(set(gs))==len(gs) and len(set(cs))==len(cs)==u.n_registered
    return gs,cs,np.fromfile(p/"p.bin","<i4"),load(p/"matrix.json")
def read_counts(u,block=320):
    genes,cells,ptr,meta=rawinfo(u);p=folder(u)
    xs=np.memmap(p/"x.bin",mode="r",dtype="<f8");ix=np.memmap(p/"i.bin",mode="r",dtype="<i4")
    assert ptr[-1]==len(xs)==len(ix)==meta["nnz"]
    for start in range(0,len(cells),block):
        end=min(start+block,len(cells));j,k=int(ptr[start]),int(ptr[end])
        mat=sparse.csc_matrix((xs[j:k],ix[j:k],ptr[start:end+1]-j),shape=(len(genes),end-start))
        yield start,end,mat
def case(u):return read(PROJECT/current_source_path(u.case_file),usecols=["cell_id","D","n_counts",Y,SIG+"__ucell_signed__score",SIG+"__bcs__score",SIG+"__ucell_signed__label",SIG+"__bcs__label"])
def check_axis(u,d,cs):
    ids=[u.source_id+":"+c for c in cs] if u.dataset_id==PRIMARY[1] else cs
    assert ids==d.cell_id.tolist(),("group-native cell axis",u.unit_id)
def freeze_check():verify(load(CHK/"plan.json")["core"])
def getsets(study,mode):
    if mode=="real":return [real()]
    gate=load(CHK/(study+"_bank.json"));verify([gate["accepted_file"]])
    return load(PROJECT/current_source_path(gate["accepted_file"]["path"]))
def stage_key(mode,study,unit):return f"{mode}_{study}_{unit}"
