import sys
import platform
import subprocess
import numpy as np
import scipy
from common import *

def main():
    target = ROOT / "protocol.json"
    if target.exists():
        f = load(target)
        verify(f["sources"] + f["sealed_outputs"])
        print("Existing dated freeze verified", f["time_beijing"], flush=True)
        return
    assert not any((ROOT / "cache").glob("*/scores"))
    gate = load(REPAIR / "current_repair_release.json")
    errata = REPAIR / gate["active_eligibility_errata"]
    assert gate["scientific_method_gate"] == GATE and gate["allowed_use"] == "algorithm_and_data_chain_diagnostics_only"
    assert not gate["allow_full_scientific_analysis"] and STUDY not in load(errata)["overrides"]
    p = load(SIX / "protocol.json")
    verify(p["frozen_external_inputs"] + p["data_and_protocol_inputs"])
    o = load(SIX / "checks/verification.json")
    assert (o["n_supported_donor_control_rows"], o["n_nucleus_control_pairs"]) == (54,292962)
    assert o["n_official_numeric_or_finite_disagreements"] == o["n_official_label_or_joint_disagreement_cells"] == 0
    units = read(SIX / "inputs/units.csv")
    identity = read(IDENTITY).query("tissue == 'tumor' and identity_status == 'PASS'")
    units = units.merge(identity[["unit_id","donor_id","donor","GEX_gsm","GEX_library","tissue"]], on=["unit_id","donor_id"],validate="one_to_one")
    assert units.unit_id.tolist() == UNITS and units.n_registered.sum() == 48827
    write(ROOT / "inputs/units.csv", units)
    files = [REPAIR / "current_repair_release.json",errata,REPAIR/"README.md",IDENTITY,
             ROOT/"冻结方案.md",Path(__file__),ROOT/"scripts/common.py",
             BANKS/"protocol.json",SIX/"protocol.json",SIX/"checks/verification.json",
             BANKS/"tables/new_list_identity.csv",OLD/"protocol.json",OLD/"scripts/score.py",OLD/"scripts/study.py",
             CLASSIFY,M1,SIX/"scripts/depth_support.R",OLD/"scripts/independent.R",SIX/"inputs/units.csv",
             SIX/"tables/technical_support_by_donor_and_control.csv",SIX/"tables/method_group_denominators.csv",
             PROJECT/".agents/skills/statistical-analysis/SKILL.md"]
    # Source hashes for the raw, native axes, ranks and depth tables are authenticated by the prior protocol.
    outputs = [ROOT/"inputs/units.csv"]
    identities = read(BANKS/"tables/new_list_identity.csv")
    for bank in ("A","B"):
        b = bank_dir(bank)
        receipt = BANKS/"checks"/f"bank_{bank}_gate.json"
        signed = load(receipt)
        verify(signed["evidence"])
        rows = load(b/"all_sets.json")
        attempts = read(b/"attempts.csv")
        assert [r["id"] for r in rows] == IDS == attempts.set_id.tolist()
        assert (attempts.match_pass & attempts.generated).all() and signed["qualified"] == 199
        genes = (RAW/UNITS[0]/"genes.txt").read_text(encoding="utf-8-sig").splitlines()
        axis = set(genes)
        fold = {}
        for g in genes:
            fold.setdefault(g.lower(), []).append(g)
        assert len(set(units.native_gene_sha256)) == 1
        assert units.native_gene_sha256.iloc[0] == sha(RAW/UNITS[0]/"genes.txt")
        for r in rows:
            assert len(set(r["up"]+r["down"]))==500 and len(r["up"])==len(r["down"])==250
            for arm,n in (("up",246),("down",244)):
                mapped = [g for g in r[arm] if g in axis]
                alias = [a for g in r[arm] for a in fold.get(g.lower(),())]
                assert len(mapped)==n and mapped == alias
        files += [b/"all_sets.json",b/"attempts.csv",receipt]
        stamp = ROOT/"cache"/bank/"config/GSE294559_bank.json"
        save(stamp, dict(bank=bank, revision=VERSION, lists=record(b/"all_sets.json"), qualified=199, row_ids=IDS))
        outputs.append(stamp)
    assert len(identities)==398 and identities.full_signed_sha256.nunique()==identities.mapped_signed_sha256.nunique()==398
    save(target, dict(version=VERSION,time_beijing=now(),scope=gate["allowed_use"],scientific_gate=GATE,chosen_reference="Donor detection deviations plus archived matching coordinates",
        new_outcome_opened=False,n_donors=9,donor_units=UNITS,n_unique_nuclei=48827,per_bank=199,unseen_lists=392,
        independent_fixtures={"new_ids_per_bank":["C004","C100","C199"],"native_indices":"24 equally spaced inclusive rank-order column indices per donor"},
        future_rank="Separately per bank, complete same 9 donors and matched cultures only; k=sum(control>=real); m=#eligible; (k+1)/(m+1); type-7 control quantiles. Missing or held fields NULL.",
        archived_evidence="Old CRC 0/170, Krieger 0/191, real means already known before this supplement.",
        software=dict(Python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,R="4.4.0",UCell="2.8.0",Beyondcell="2.2.2"),
        sources=[record(f) for f in files],sealed_outputs=[record(f) for f in outputs]))
    event("protocol_frozen", "Outcomes held. Two immutable banks, 9 native units, ranking specified before new scores.", ["statistical-analysis"])
    print("Frozen", now(), "398 lists, 9 units, 48827 unique nuclei", flush=True)

if __name__ == "__main__":
    main()
