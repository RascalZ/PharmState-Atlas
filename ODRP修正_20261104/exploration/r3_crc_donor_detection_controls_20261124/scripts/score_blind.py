"""Run the exact archived CRC scoring functions with only raw RNA depth in the case adapter."""
import io
import sys
from common import *
import numpy as np
from scipy import sparse

def guard():
    allowed = {PROJECT/r["path"] for r in load(SIX/"protocol.json")["frozen_external_inputs"]}
    allowed.update({SIX/"protocol.json",BANKS/"protocol.json"})
    for u in UNITS:
        allowed.add(SIX/"inputs/native_depth"/(u+".csv.gz"))
    accessed = set()
    def watch(event_name,args):
        if event_name != "open" or isinstance(args[0],int):
            return
        path=Path(os.path.abspath(os.fsdecode(args[0])))
        if not path.is_relative_to(PROJECT) or path.is_relative_to(ROOT) or path.is_relative_to(Path(sys.prefix)):
            return
        if path not in allowed or args[2] & (os.O_WRONLY|os.O_RDWR|os.O_CREAT|os.O_APPEND|os.O_TRUNC):
            raise PermissionError("Outside the frozen scoring inputs: " + str(path))
        accessed.add(path)
    sys.addaudithook(watch)
    return accessed

def score():
    plan = load(ROOT/"protocol.json")
    assert plan["scientific_gate"] == GATE
    accessed = guard()
    utable = read(ROOT/"inputs/units.csv")
    env = dict(np=np, pd=pd, sparse=sparse, io=io, read=read, write=write, save=save, load=load, sha=sha, ack=record,
               verify=verify, now=now, CACHE=OLD/"cache", rel=lambda p: os.path.relpath(p,ROOT),
               PRIMARY=(STUDY,"Krieger2021_PDAC"), folder=lambda u: RAW/u.unit_id,
               case=lambda u:read(SIX/"inputs/native_depth"/(u.unit_id+".csv.gz"),usecols=["cell_id","n_counts"]),
               CODE={"not_scored":0,"middle":1,"boundary_tie":2,"pred_R":3,"pred_S":4,"unclassifiable":5})
    functions(CLASSIFY,{"classify"},env)
    functions(OLD/"scripts/study.py",{"rawinfo","read_counts","check_axis"},env)
    functions(OLD/"scripts/score.py",{"score_unit","r_readback","pd_readback","original_arm","group_code"},env)
    for bank in ("A","B"):
        config = ROOT/"cache"/bank/"config"
        stamp = load(config/"GSE294559_bank.json")
        verify([stamp["lists"]])
        rows = [dict(r, id=bank+"_"+r["id"]) for r in load(bank_dir(bank)/"all_sets.json")]
        assert [r["id"] for r in rows] == [bank+"_"+k for k in IDS]
        env.update(ROOT=ROOT/"cache"/bank, CHK=config, getsets=lambda study,mode: rows if (study,mode)==(STUDY,"controls") else [])
        for u in utable.itertuples(index=False):
            env["score_unit"](u,"controls")
    save(ROOT/"checks/scoring.json", dict(time_beijing=now(),version=VERSION,donor_list_rows=3582,
        external_files_read=sorted(p.relative_to(PROJECT).as_posix() for p in accessed),
        receipts=[record(cache(b,u)/"score.json") for b in ("A","B") for u in UNITS]))
    print("Scoring and input audit complete", flush=True)

if __name__=="__main__":
    score()
