"""Pin signed candidates, method engines, and replay evidence before any control M1 fit."""
from study import *

def seal(phase):
    freeze_check()
    studies=PRIMARY if phase=="primary" else EXTRA
    dst=CHK/(phase+"_pre_effect_seal.json")
    if dst.exists():
        verify(load(dst)["files"])
        return
    roots=roster(phase)
    if any((FIT/"controls"/u/"model.json").exists() for u in roots.unit_id):
        raise RuntimeError("A control effect already exists without its pre-fit seal")
    paths=[ROOT/"protocol.json",TAB/(phase+"_real_replay.csv")]
    for name in ("prepare.py","ranks.R","score.py","model.R","evaluate.py","match.py","study.py"):
        paths.append(ROOT/"scripts"/name)
    banks=set()
    if phase=="primary":
        paths.append(CHK/"shared_bank_choice.json")
        banks.add("shared_primary")
    for s in studies:
        f=CHK/(s+"_bank.json");a=load(f)
        paths.extend([f,PROJECT/current_source_path(a["accepted_file"]["path"])]);banks.add(a["selected_bank"])
    for b in sorted(banks):
        paths.extend(sorted(p for p in (ROOT/"controls"/b).iterdir() if p.is_file()))
    save(dst,{"time":now(),"stage":"Input lists and the scoring, fitting and ranking rules sealed before the first new control effect. Native score caches may already exist.","files":[ack(p) for p in paths]})
    print("PRE_EFFECT_SEAL",phase,len(paths))
if __name__=="__main__":seal(sys.argv[1])
