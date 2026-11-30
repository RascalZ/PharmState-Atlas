"""Check paired event arithmetic and assemble study-separated R4 results."""
import argparse
from common import *


def validate_events(df):
    have = df.status.eq("ESTIMABLE_ACTUAL")
    cols = ["n_S", "n_R", "events_S", "events_R", "S_fraction", "R_fraction", "difference_pp"]
    assert have.equals(df[cols].notna().all(axis=1))
    assert df.loc[~have, cols].isna().all().all() and df.loc[~have,"reason"].str.len().gt(0).all()
    keep = df[have]
    for arm in ("S","R"):
        N = keep["n_"+arm]
        E = keep["events_"+arm]
        assert (N.ge(100) & E.ge(0) & E.le(N) & (E % 1 == 0) & (N % 1 == 0)).all()
        assert np.allclose(keep[arm+"_fraction"], E/N, atol=1e-12,rtol=0)
    np.testing.assert_allclose(keep.difference_pp,100*(keep.S_fraction-keep.R_fraction),atol=1e-10,rtol=0)


def validate_baseline():
    verify_manifest(CHECK / "r4_baseline_input_hashes.csv")
    p = read(TABLE / "colow_version_pairs.csv")
    x = read(TABLE / "colow_baseline.csv")
    validate_events(x)
    assert len(p)==32 and len(x)==64
    assert not x.duplicated(["dataset_id","donor_id","method","version"]).any()
    pos = p[p.status.eq("ESTIMABLE_PAIRED")].copy()
    assert len(pos)==31 and pos.event_case_checked.sum()==27
    assert p[p.status.eq("HOLD")].unit_id.tolist()==["p003"]
    k = ["dataset_id","unit_id","donor_id","method"]
    full, sens = [x[x.version.eq(v)].set_index(k,verify_integrity=True) for v in (FULL,SENS)]
    both = full.status.eq("ESTIMABLE_ACTUAL") & sens.status.eq("ESTIMABLE_ACTUAL")
    assert int(both.sum())==31
    subset = pos.set_index(k).reindex(full.index[both])
    assert full.loc[both & ~subset.event_case_checked.reindex(full.index, fill_value=False),
                    "model_status"].eq("HOLD_conditional").all()
    np.testing.assert_allclose(subset.delta_pp, sens.loc[both,"difference_pp"]-full.loc[both,"difference_pp"],
                               atol=1e-10,rtol=0)
    for a in ("S","R"):
        old, new = full.loc[both,"events_"+a], sens.loc[both,"events_"+a]
        n = full.loc[both,"n_"+a]
        assert n.equals(sens.loc[both,"n_"+a])
        assert ((subset["gain_"+a]>=0) & (subset["loss_"+a]>=0)).all()
        assert (old + subset["gain_"+a] - subset["loss_"+a]).equals(new)
    assert full.loc[both,["q25_EMT","q25_hypoxia"]].equals(sens.loc[both,["q25_EMT","q25_hypoxia"]])
    pos_sign = np.sign(pos.old_difference_pp)
    new_sign = np.sign(pos.new_difference_pp)
    jwrite(CHECK / "r4_baseline_qa.json",{"status":"PASS","checked_at":now(),
        "verified_archive_cell_event_replays":int(pos.event_case_checked.sum()),
        "paired_actual_positions":len(pos),"planned_positions":len(p),
        "unchanged_arms_support_and_EMT_hypoxia_Q25":True,"reconciled_gain_loss_each_arm":True,
        "max_abs_change_pp":float(pos.delta_pp.abs().max()),
        "direction_changes_including_zero":int((pos_sign!=new_sign).sum())})
    log_event("R4_baseline","complete","159 per-cell replay and frozen 158 event changes verified",
              ("statistical-analysis",))
    print("R4_BASELINE_PASS",len(pos),"of",len(p),"paired positions",flush=True)


def build_study_summaries(plan):
    verify_manifest(CHECK / "r4_gse214295_input_hashes.csv")
    files = [TABLE / name for name in ("colow_baseline.csv","colow_gse214295.csv","colow_gse296813.csv")]
    slices = []
    for p in files:
        if not p.exists() and p == files[-1]:
            continue
        df = read(p)
        validate_events(df)
        df["outcome_table"] = loc(p)
        slices.append(df)
    all_effects = pd.concat(slices,ignore_index=True)
    cohorts = {
        PDAC:"PDAC PDO",
        HCMI:"pancreatic adenocarcinoma models; three PDAC and one adenocarcinoma NOS",
        "GSE214295":"pancreatobiliary PDO; two PDAC and one CCA in original article",
        "GSE296813":"PDAC PDO; CRU5002 DMSO vehicle control"
    }
    all_effects["cohort_histology"] = all_effects.dataset_id.map(cohorts)
    assert all_effects.cohort_histology.notna().all()
    all_effects["histology_resolution"] = all_effects.dataset_id.map({
        PDAC:"PDAC study",HCMI:"0110 adenocarcinoma NOS; other three PDAC",
        "GSE214295":"GSM to histology mapping unresolved",
        "GSE296813":"four named tumour controls in article"
    })
    all_effects["registered_donors"] = all_effects.groupby("dataset_id").donor_id.transform("nunique")
    all_effects["direction"] = all_effects.difference_pp.map(direction)
    all_effects["near_zero"] = all_effects.difference_pp.apply(
        lambda v: bool(abs(v)<plan["near_zero_display_pp"]) if np.isfinite(v) else None)
    assert not all_effects.duplicated(["dataset_id","donor_id","method","version"]).any()
    assert set(all_effects.version) == {FULL,SENS}
    orig_ind = all_effects[all_effects.dataset_id.eq("GSE214295") & all_effects.version.eq(FULL)]
    assert len(orig_ind)==6 and orig_ind.status.eq("HOLD").all()
    rows = []
    for k,a in all_effects.groupby(["dataset_id","method","version"],sort=True):
        n = a[a.status.eq("ESTIMABLE_ACTUAL")]
        s = n.difference_pp
        rows.append(dict(zip(["dataset_id","method","version"],k)) | {
            "registered_donors":len(a),"estimable_donors":len(n),"hold":len(a)-len(n),
            "cohort_histology":a.cohort_histology.iloc[0],
            "positive":int(s.gt(0).sum()),"negative":int(s.lt(0).sum()),"zero":int(s.eq(0).sum()),
            "near_zero_abs_lt_1_pp":int(s.abs().lt(plan["near_zero_display_pp"]).sum()),
            "any_zero_event_arm":int((n.events_S.eq(0)|n.events_R.eq(0)).sum()),
            "mean_S_pct":100*n.S_fraction.mean(),"mean_R_pct":100*n.R_fraction.mean(),
            "mean_difference_pp":s.mean(),"min_difference_pp":s.min(),"max_difference_pp":s.max(),
            "hold_reasons":" | ".join(sorted(set(a.loc[a.status.eq('HOLD'),'reason']))),
        })
    write(TABLE / "colow_donors.csv",all_effects)
    write(TABLE / "colow_studies.csv",rows)
    log_event("R4_external","complete","Original 159 HOLD rechecked, 158 actual results by study",
              ("statistical-analysis","database-lookup"))
    print(pd.DataFrame(rows)[["dataset_id","method","version","estimable_donors","positive","negative",
                              "mean_difference_pp"]].to_string(index=False))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage",choices=("baseline","all"))
    args = parser.parse_args()
    plan = validate_freeze()["r4"]
    if args.stage == "baseline":
        validate_baseline()
    else:
        build_study_summaries(plan)


if __name__ == "__main__":
    main()
