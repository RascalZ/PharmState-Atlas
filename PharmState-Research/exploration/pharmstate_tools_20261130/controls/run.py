"""Compare archived matched expression/detection banks on the new DNA repair endpoint."""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CASE = HERE.parent / "case"
EXP = HERE.parent.parent
BANK = EXP / "r3_irinotecan_matched_signature_controls_20261123"
PROJECT = EXP.parent.parent
sys.path.insert(0, str(EXP.parent / "scripts"))
from source_paths import current_source_path
STUDIES = {"GSE294559": "gse294559", "Krieger2021_PDAC": "krieger"}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def verified(record):
    path = PROJECT / current_source_path(record["path"])
    with path.open("rb") as file:
        digest = hashlib.file_digest(file, "sha256").hexdigest()
    if digest != record["sha256"]:
        raise ValueError(f"Source fingerprint changed: {path}")
    return path


def main():
    coverage = pd.read_csv(CASE / "coverage.csv")
    roster = pd.read_csv(BANK / "inputs/roster.csv")
    bank_records = []
    unit_tables = []
    with tempfile.TemporaryDirectory(prefix="pharmstate_reference_") as temporary:
        tmp = Path(temporary)
        for dataset, study in STUDIES.items():
            receipt = read_json(BANK / "checks" / f"{dataset}_bank.json")
            genesets = read_json(verified(receipt["accepted_file"]))
            attempts = pd.read_csv(verified(receipt["attempts_file"]))
            attempts = attempts.loc[attempts.dataset_id == dataset]
            gp = coverage.loc[coverage.study == study]
            primary = set(gp.loc[gp.primary, "gene"])
            intended = set(gp.loc[~gp.in_signature & ~gp.in_cycle, "gene"])
            assert primary and primary <= intended and len(attempts) == 199
            sets = {row["id"]: set(row["up"] + row["down"]) for row in genesets}
            assert set(attempts.loc[attempts.match_pass, "set_id"]) == set(sets)
            for row in attempts.itertuples():
                eligible = row.set_id in sets
                overlap = primary & sets[row.set_id] if eligible else set()
                bank_records.append(dict(study=study, set_id=row.set_id, match_pass=eligible,
                    match_reason=row.reason, readout_members=len(primary),
                    overlapping_genes="|".join(sorted(overlap)) if eligible else None,
                    overlap_n=len(overlap) if eligible else None))
            for unit in roster.loc[roster.dataset_id == dataset].itertuples():
                key = unit.unit_id
                cells = pd.read_csv(CASE / "cells" / f"{key}.csv.gz")
                with np.load(CASE / "cells" / f"{key}.npz", allow_pickle=False) as block:
                    genes = list(block["genes"].astype(str))
                    y = block["expression"][:,[genes.index(g) for g in sorted(primary)]]
                assert y.shape == (unit.n_registered,len(primary))
                assert np.allclose(y.mean(axis=1),cells.primary,rtol=0,atol=1e-10)
                src = BANK / "scores/controls" / key
                sig = read_json(src / "score.json")
                verified(sig["cell_axis"])
                for rec in sig["files"]:
                    if Path(rec["path"]).name in {"joint.bin","ucell.bin","set_ids.txt","group_audit.csv"}:
                        verified(rec)
                order = (src / "set_ids.txt").read_text().splitlines()
                assert set(order) == set(sets)
                audit = pd.read_csv(src / "group_audit.csv")
                assert len(audit) == len(sets)*2 and set(audit.method) == {"ucell_signed","bcs"}
                qualified = audit.groupby("set_id").status.apply(lambda x: all(x=="groupable"))
                sums = y.sum(axis=1)
                gene_order = {g:i for i,g in enumerate(sorted(primary))}
                rows = []
                with (tmp / "response.bin").open("wb") as output:
                    for sid in order:
                        removed = sorted(primary & sets[sid])
                        n = len(primary)-len(removed)
                        sufficient = n >= 15 and 2*n >= len(intended-sets[sid])
                        val = (sums-y[:,[gene_order[g] for g in removed]].sum(axis=1))/n if removed else cells.primary.to_numpy()
                        np.asarray(val,dtype="<f8").tofile(output)
                        rows.append(dict(set_id=sid,overlap_n=len(removed),readout_n=n,
                            eligible=bool(qualified[sid] and sufficient),genes="|".join(removed)))
                pd.DataFrame(rows).to_csv(tmp/"meta.csv",index=False)
                cmd=["D:/Env/R-4.4.0/bin/Rscript.exe","--vanilla","compare.R",str(tmp),key,study]
                subprocess.run(cmd,cwd=HERE,env={**os.environ,"LC_ALL":"C","OPENBLAS_NUM_THREADS":"1"},check=True)
                tab=pd.read_csv(tmp/"effects.csv")
                tab["unit"]=key
                tab["donor"]=unit.donor_id
                tab["study"]=study
                unit_tables.append(tab)
                print(study,key,len(tab),flush=True)
    units=pd.concat(unit_tables,ignore_index=True)
    banks=pd.DataFrame(bank_records)
    units.to_csv(HERE/"unit_reference.csv.gz",index=False)
    banks.to_csv(HERE/"bank_membership.csv",index=False)
    actual=pd.read_csv(CASE/"donor_effects.csv")
    actual=actual[(actual.geneset=="primary") & (actual.model=="depth_cycle") & actual.effect.notna()]
    summary=[]
    paired=[]
    for study in STUDIES.values():
        baseline=actual[actual.study==study].set_index("unit").effect
        sub=units[units.study==study].copy()
        check=sub[sub.overlap_n.eq(0)&sub.real.notna()]
        for unit,rows in check.groupby("unit"):
            assert unit in baseline and np.allclose(rows.real,baseline[unit],atol=1e-9,rtol=0)
        for sid,rows in sub.groupby("set_id"):
            eligible=rows[rows.unit.isin(baseline.index)&rows.control.notna()&rows.real.notna()]
            paired.append(dict(study=study,set_id=sid,overlap_n=rows.overlap_n.iloc[0],units=len(eligible),
                 complete=set(eligible.unit)==set(baseline.index) and len(baseline)>0,
                 real=eligible.real.mean(),control=eligible.control.mean(),
                 paired_unit_ids="|".join(sorted(eligible.unit))))
        dataset=pd.DataFrame(paired)
        dataset=dataset[dataset.study==study]
        bank=banks[banks.study==study]
        for label,selection in (("fixed",dataset.overlap_n.eq(0)),("symmetric",dataset.overlap_n.ge(0))):
            selected=dataset[selection]
            whole=selected[selected.complete]
            diff=whole.control-whole.real
            summary.append(dict(study=study,reference=label,planned=len(bank),
                match_pass=int(bank.match_pass.sum()),member_qualified=len(selected),
                real_units=len(baseline),complete=len(whole),ge=int((diff>=0).sum()),
                le=int((diff<=0).sum()),median_difference=diff.median(),
                smoothed_upper=(1+(diff>=0).sum())/(1+len(diff)) if len(diff) else None,
                limited=len(whole)<100))
    pd.DataFrame(paired).to_csv(HERE/"paired_reference.csv",index=False)
    pd.DataFrame(summary).to_csv(HERE/"reference_summary.csv",index=False)


if __name__=="__main__":
    main()

