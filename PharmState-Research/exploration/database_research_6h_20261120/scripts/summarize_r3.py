"""Reconcile archived M0 and summarize paired unit/donor contrasts."""
from common import *

STEPS = ("M0_full", "M0_on_M1", "M1")
DESIGNS = ("available", "same_units_both_each_step", "same_units_three_steps",
           "same_units_both_three_steps")


def stat(values, near_zero):
    clean = values.dropna()
    return {"estimable_donors": len(clean), "positive": int(clean.gt(0).sum()),
            "negative": int(clean.lt(0).sum()), "zero": int(clean.eq(0).sum()),
            "strictly_near_zero": int(((clean.abs() < near_zero) & (clean != 0)).sum()),
            "mean": clean.mean(), "median": clean.median(), "minimum": clean.min(), "maximum": clean.max()}


def main():
    plan = validate_freeze()["r3"]
    cutoff = plan["near_zero_display_abs"]
    unit_path = TABLE / "five_fu_units.csv"
    d = read(unit_path)
    keys = ["dataset_id", "donor_id", "unit_id", "method", "version"]
    assert len(d) == 252 and not d.duplicated(keys).any()
    m0_diff = (d.M0_full-d.archived_m0_effect).abs()
    direct = (d.M0_on_M1-d.M0_on_M1_direct).abs()
    assert d.M0_full.notna().equals(d.archived_m0_effect.notna()) and m0_diff.max() < 1e-10
    assert direct.max() < 1e-10 and d.M0_on_M1.notna().equals(d.M1.notna())

    dk = ["dataset_id", "donor_id", "version"]
    out = []
    for key, all_methods in d.groupby(dk, sort=True):
        wide = all_methods.pivot(index="unit_id", columns="method", values=list(STEPS))
        both_step = {step: set(wide.index[wide[step].notna().all(axis=1)]) for step in STEPS}
        both_three = set.intersection(*both_step.values())
        for m in METHODS:
            one = all_methods[all_methods.method.eq(m)].set_index("unit_id",verify_integrity=True)
            three = set(one.index[one[list(STEPS)].notna().all(axis=1)])
            r = dict(zip(dk,key)) | {"method":m,"stratum":one.stratum.iloc[0],
                                    "signature_id":FU,"signature_source":"CTRP","program":"cycle_program",
                                    "n_units_registered":len(one), "unit_result_source":loc(unit_path)}
            for step in STEPS:
                candidates = {
                    "available": set(one.index[one[step].notna()]),
                    "same_units_both_each_step": both_step[step],
                    "same_units_three_steps": three,
                    "same_units_both_three_steps": both_three,
                }
                for design, roster in candidates.items():
                    u = one.loc[sorted(roster)]
                    value = u[step].mean()
                    prefix = f"{step}__{design}"
                    r[prefix] = value
                    r[prefix + "__n_units"] = len(roster)
                    r[prefix + "__unit_ids"] = "|".join(sorted(roster))
                    r[prefix + "__direction"] = direction(value)
                    r[prefix + "__near_zero"] = bool(abs(value) < cutoff) if np.isfinite(value) else None
                    arm_prefix = "archived_m0_n_" if step=="M0_full" else "n_support_"
                    for a in ("S","R"):
                        r[prefix+"__n_"+a] = u[arm_prefix+a].sum(min_count=1)
            suffix = "__same_units_both_three_steps"
            r["selection_change"] = r["M0_on_M1"+suffix]-r["M0_full"+suffix]
            r["adjustment_change"] = r["M1"+suffix]-r["M0_on_M1"+suffix]
            for stage, failcol in (("M0", "archived_m0_status"), ("M1", "M1_HOLD_reason")):
                missing = one.loc[one["M0_full" if stage=="M0" else "M1"].isna(), failcol]
                r[stage+"_HOLD_reasons"] = " | ".join(f"{unit}:{why}" for unit,why in missing.items())
            out.append(r)
    donors = pd.DataFrame(out)
    assert len(donors) == 88
    arch_path = PRIOR / "tables/five_fu_donor_pairs.csv"
    prior = read(arch_path).set_index(["dataset_id","donor_id"],verify_integrity=True)
    donor_checks = []
    for r in donors[donors.version.eq(VERSIONS[0])].to_dict("records"):
        old = prior.loc[r["dataset_id"],r["donor_id"]]
        methods = r["method"]
        base = r["M0_full__available"]
        paired = r["M0_full__same_units_both_each_step"]
        other = old[methods+"_effect_own_units"]
        other_pair = old[methods+"_effect_paired_units"]
        diff = abs(base-other)
        diff_pair = abs(paired-other_pair)
        assert (pd.isna(base) and pd.isna(other)) or diff < 1e-10
        assert (pd.isna(paired) and pd.isna(other_pair)) or diff_pair < 1e-10
        assert r["M0_full__available__n_units"] == old[methods+"_n_units_estimable"]
        assert r["M0_full__same_units_both_each_step__n_units"] == old.n_units_with_both_effects
        donor_checks.append({k:r[k] for k in dk+["method"]} | {
            "common_raw4_M0":base,"archive_M0":other,"abs_diff":diff,
            "common_raw4_M0_both_units":paired,"archive_M0_both_units":other_pair,
            "abs_diff_both_units":diff_pair,"archive_source":loc(arch_path)})
    replay = pd.DataFrame(donor_checks)
    expected = {(PDAC,"ucell_signed"):(12,7,5), (PDAC,"bcs"):(12,12,0),
                (GBM,"ucell_signed"):(7,0,7), (GBM,"bcs"):(7,1,6)}
    for (study,m), x in replay.groupby(["dataset_id","method"]):
        y = x.common_raw4_M0.dropna()
        assert (len(y),y.gt(0).sum(),y.lt(0).sum()) == expected[study,m]
    write(CHECK / "five_fu_m0_replay.csv",replay)
    write(TABLE / "five_fu_donors.csv",donors)

    panels, summaries, loo, agreement = [], [], [], []
    for key, a in donors.groupby(["dataset_id","version","method"],sort=True):
        keyrow = dict(zip(["dataset_id","version","method"],key))
        for step in STEPS:
            for design in DESIGNS:
                col = f"{step}__{design}"
                info = keyrow | {"step":step,"estimand_roster":design,"registered_donors":len(a),
                                  "units_estimable":int(a[col+"__n_units"].sum())}
                summaries.append(info | stat(a[col],cutoff))
                for _, r in a.iterrows():
                    val = r[col]
                    panels.append(info | {"donor_id":r.donor_id, "effect":val,
                        "n_units":r[col+"__n_units"],"unit_ids":r[col+"__unit_ids"],
                        "n_S":r[col+"__n_S"],"n_R":r[col+"__n_R"],"direction":direction(val),
                        "near_zero":r[col+"__near_zero"],"M0_HOLD_reasons":r.M0_HOLD_reasons,
                        "M1_HOLD_reasons":r.M1_HOLD_reasons})
                if design == "same_units_both_three_steps":
                    x = a.dropna(subset=[col]).set_index("donor_id")[col]
                    for donor in x.index:
                        remaining = x.drop(donor)
                        loo.append(info | {"excluded_donor":donor,"n_remaining":len(remaining),
                                           "mean_remaining":remaining.mean(),"mean_full_roster":x.mean()})
    for key, a in donors.groupby(dk,sort=True):
        vals = a.set_index("method",verify_integrity=True)
        for step in STEPS:
            col = step+"__same_units_both_three_steps"
            effects = vals[col]
            assert effects.isna().nunique() == 1
            status = "HOLD" if effects.isna().all() else (
                "both_positive" if effects.min()>0 else "both_negative" if effects.max()<0
                else "disagreement_or_zero")
            agreement.append(dict(zip(dk,key)) | {"step":step,"method_pair":status,
                "ucell_signed":effects["ucell_signed"],"bcs":effects["bcs"],
                "n_units_both":vals[col+"__n_units"].iloc[0],
                "either_near_zero": None if status=="HOLD" else bool((effects.abs()<cutoff).any())})
    write(TABLE / "five_fu_plot_source.csv",panels)
    write(TABLE / "five_fu_studies.csv",summaries)
    write(TABLE / "five_fu_leave_one_out.csv",loo)
    write(TABLE / "five_fu_method_agreement.csv",agreement)
    jwrite(CHECK / "r3_qa.json",{"status":"PASS","checked_at":now(),"unit_rows":len(d),
        "donor_rows":len(donors),"main_M0_donor_signs_replayed":True,
        "max_unit_m0_archive_abs_error":float(m0_diff.max()),
        "max_M0_same_cell_direct_abs_error":float(direct.max()),
        "max_donor_archive_abs_error":float(replay.abs_diff.max()),
        "max_both_method_donor_archive_abs_error":float(replay.abs_diff_both_units.max()),
        "near_zero_abs_display":cutoff,"paired_across_steps_and_methods":True,
        "science_status":"exploratory; author signoff pending"})
    log_event("R3", "complete", "Unit M0, same-cell direct difference and donor replay PASS",
              ("statistical-analysis",))
    print("R3_PASS",len(d),"unit rows",len(donors),"donor rows",flush=True)


if __name__ == "__main__":
    main()
