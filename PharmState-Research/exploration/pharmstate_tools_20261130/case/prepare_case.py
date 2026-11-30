"""Prepare checked per-cell fixed readouts for the two approved cultures series."""
import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

OUT = Path(__file__).resolve().parent
EXP = OUT.parent.parent
PROJECT = EXP.parent.parent
HIST = EXP / "r3_irinotecan_matched_signature_controls_20261123"
sys.path.insert(0, str(HIST / "scripts"))
import study as old
import numpy as np
import pandas as pd

NAMES = {"GSE294559": "gse294559", "Krieger2021_PDAC": "krieger"}
GMT = EXP / "pdac_predicted_sr_20261105/assets/h.all.v2025.1.Hs.symbols.gmt"
RESPONSE = PROJECT / "PharmState Atlas/evidence/sources/measured_responses_pilot12.csv"
LIB = EXP / "cross_cancer_state_refinement_20261110/support_lib.R"
SOURCES = [GMT, RESPONSE, LIB, old.SIGN, old.GENES, HIST / "inputs/roster.csv",
           HIST / "checks/primary_real_replay.json", HIST / "checks/plan.json",
           PROJECT / "PharmState-Research/current_repair_release.json",
           PROJECT / "PharmState-Research/cohort/eligibility_errata_20261104.json",
           PROJECT / "PharmState-Research/reports/20261130_PharmState_网站工具与通路分析方案.md",
           OUT / "protocol.json"]
def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def write_json(p, o):
    p.write_text(json.dumps(o, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")

def main():
    records = {p.relative_to(PROJECT).as_posix(): sha(p) for p in SOURCES}
    freeze = OUT / "freeze.json"
    if not freeze.exists():
        write_json(freeze, dict(time=datetime.now(timezone.utc).isoformat(), inputs=records, stage="before new endpoint computation"))
    registered = json.loads(freeze.read_text(encoding="utf-8"))["inputs"]
    assert {old.current_source_path(k): value for k, value in registered.items()} == records
    release = json.loads(SOURCES[8].read_text(encoding="utf-8-sig"))
    assert not release["allow_production_website_import"] and not release["allow_full_scientific_analysis"]
    err = old.load(SOURCES[9])
    assert not set(NAMES) & set(err["overrides"])
    members = [l.strip().split("\t")[2:] for l in GMT.read_text().splitlines() if l.startswith("HALLMARK_DNA_REPAIR\t")]
    assert len(members)==1 and len(set(members[0]))==len(members[0])
    hallmark = set(members[0]); cycle = old.outcomes(); sig = old.real()
    used = set(sig["up"]+sig["down"]); original_primary = hallmark.difference(cycle,used)
    m = old.roster("primary").copy().reset_index(drop=True)
    assert len(m)==21 and m.input_present.all() and m.donor_id.is_unique and m.unit_id.is_unique
    assert set(m.historical_status)=={"eligible_support"}
    m["study"] = m.dataset_id.map(NAMES)
    m["donor"] = m.donor_id.str.split("::").str[-1]
    m["unit"] = m["unit_id"]
    m[["study","donor","unit","dataset_id","donor_id","gsm","source_id","n_registered","raw_folder","case_file","historical_status"]].to_csv(OUT/"roster.csv",index=False)
    axes = {u.unit_id: set(old.rawinfo(u)[0]) for u in m.itertuples()}
    shared = {s: set.intersection(*(axes[u] for u in stratum.unit)) for s,stratum in m.groupby("study")}
    common = original_primary.intersection(*shared.values())
    cover=[]; plans={}
    for s, measurable in shared.items():
        plans[s] = dict(full=sorted(hallmark & measurable), primary=sorted(original_primary & measurable), common=sorted(common))
        for gene in sorted(hallmark):
            cover.append(dict(study=s, gene=gene, in_signature=gene in used, in_cycle=gene in cycle,
                         measured_all_units=gene in measurable, **{v:gene in genes for v,genes in plans[s].items()}))
    pd.DataFrame(cover).to_csv(OUT/"coverage.csv",index=False)
    info={}
    for s, plan in plans.items():
        info[s]={v:dict(n_genes=len(gs),n_before_axis=len(hallmark if v=="full" else original_primary),
            sufficient=len(gs)>=15 and len(gs)>=.5*len(hallmark if v=="full" else original_primary)) for v,gs in plan.items()}
    write_json(OUT/"coverage_counts.json",info)
    (OUT/"cells").mkdir(exist_ok=True)
    a=[]
    for u in m.itertuples():
        # Fingerprints include all native sparse arrays, culture/case axes, labels, and unit profile.
        profile = old.load(HIST/"cache"/u.unit/"profile.json")
        src = [r for r in profile["source_files"] if Path(r["path"]).name in {"genes.txt","cells.txt","matrix.json","x.bin","i.bin","p.bin"} or r["path"] == u.case_file]
        assert len(src)==7
        old.verify(src)
        scoresrc=HIST/"scores/real"/u.unit
        genes,cells,_,_=old.rawinfo(u); d=old.case(u); old.check_axis(u,d,cells)
        key={g:i for i,g in enumerate(genes)}; fixed=plans[u.study]; measured=fixed["full"]
        assert set(cycle).issubset(key)
        ix=[key[g] for g in measured]; ci=[key[g] for g in cycle]
        out=np.empty((len(cells),len(measured))); err=0.
        for start,stop,block in old.read_counts(u):
            assert np.isfinite(block.data).all() and (block.data>=0).all() and np.equal(block.data,np.floor(block.data)).all()
            total=np.asarray(block.sum(axis=0)).ravel()
            assert np.array_equal(total,d.n_counts.iloc[start:stop].values) and (total>0).all()
            value=np.log1p(block[ix,:].toarray()*(1e4/total)).T
            replay=np.log1p(block[ci,:].toarray()*(1e4/total)).mean(axis=0)
            err=max(err,float(np.max(np.abs(replay-d[old.Y].values[start:stop])))); out[start:stop]=value
        assert err < 1e-10 and np.max(abs(d.D-np.log1p(d.n_counts)))<1e-10
        lab=[d[f"{old.SIG}__{m}__label"] for m in ("ucell_signed","bcs")]
        joint=np.select([(lab[0]=="pred_R")&(lab[1]=="pred_R"),(lab[0]=="pred_S")&(lab[1]=="pred_S")],[1,2],0)
        jf=np.fromfile(scoresrc/"joint.bin",dtype="u1")
        sc=np.fromfile(scoresrc/"ucell.bin",dtype="<f8")
        assert np.array_equal(joint,jf) and np.allclose(sc,d[f"{old.SIG}__ucell_signed__score"],rtol=0,atol=1e-9,equal_nan=True)
        model=d[["cell_id","D"]].copy();model["cycle164"]=d[old.Y]
        for v,gs in fixed.items():
            model[v]=out[:,[measured.index(g) for g in gs]].mean(axis=1) if info[u.study][v]["sufficient"] else np.nan
        model["joint"]=joint;model["score"]=sc
        f=OUT/"cells"/(u.unit+".csv.gz");model.to_csv(f,index=False,compression={"method":"gzip","mtime":0})
        np.savez_compressed(OUT/"cells"/(u.unit+".npz"),expression=out,genes=np.array(measured))
        a.append(dict(study=u.study,unit=u.unit,n_cells=len(d),high=int((joint==2).sum()),low=int((joint==1).sum()),max_cycle_replay_error=err,verified_source_files=src,source_reads=[dict(path=f.relative_to(PROJECT).as_posix(),sha256=sha(f)) for f in (scoresrc/"joint.bin",scoresrc/"ucell.bin",HIST/"cache"/u.unit/"profile.json")]))
        print("prepared",u.study,u.unit,len(d),flush=True)
    write_json(OUT/"input_audit.json",dict(units=a,readout=info,bounded_use="checked local R3 cultures and frozen signature for internal retrospective comparison, no global release/production change"))
if __name__=="__main__":
    main()

