"""Partition the fixed-full observed Fig. 2 difference using archived event counts."""
from common import *

GROUPS = {"named": ("GLS","MOS","PLS"), "author_unclassified": ("Unknown",),
          "unmatched": ("Unmatched",)}
RAW_CODES = {"GLS": "GLS", "MOS": "MOS", "PLS": "ALS", "Unknown": "Unknown", "Unmatched": ""}


def main():
    validate_freeze()
    log_event("HCMI_Fig2","start","Arithmetic decomposition of archived actual counts",
              ("statistical-analysis",))
    p = PRIOR / "tables/known_state_composition_and_events.csv"
    a = PRIOR / "tables/known_state_match_by_arm.csv"
    m = PRIOR / "tables/known_state_donor_model_pairs.csv"
    keys = ["dataset_id","unit_id","donor_id","method"]
    detail = read(p,keep_default_na=False)
    arm_totals = read(a).query("dataset_id == @HCMI").set_index(keys+["arm"],verify_integrity=True)
    historical = read(m).query("dataset_id == @HCMI").set_index(keys,verify_integrity=True)
    assert set(detail.dataset_id)=={HCMI} and set(detail.program_version)=={FULL}
    assert len(arm_totals)==16 and len(historical)==8
    assert historical.status.eq("HOLD").all() and historical.n_comparable_states.eq(1).all()
    baseline = read(TABLE / "colow_baseline.csv")
    baseline = baseline[baseline.dataset_id.eq(HCMI) & baseline.version.eq(FULL)].set_index(
        keys,verify_integrity=True)

    states = []
    for key,g in detail.groupby(keys+["arm"],sort=True):
        info = dict(zip(keys+["arm"],key))
        x = g.set_index("author_state",verify_integrity=True)
        A = arm_totals.loc[key]
        orig = baseline.loc[key[:-1]]
        arm = key[-1]
        N, E = int(orig["n_"+arm]), int(orig["events_"+arm])
        assert x.n_original_support.eq(N).all() and x.n_original_colow.eq(E).all()
        assert A.n_original_support==N and A.n_duplicate_nonunique==A.n_conflict==0
        n_matched = int(A.n_one_to_one)
        E_matched = int(x.n_matched_colow.iloc[0])
        assert x.n_matched_colow.eq(E_matched).all() and x.n_matched_support.eq(n_matched).all()
        omitted = set(x.index)-set(RAW_CODES)
        assert not x.loc[sorted(omitted),["n_cells","n_colow"]].to_numpy().any()
        assert A.n_other_author==0
        assert x.loc[list(GROUPS["named"]),"n_cells"].sum()==A.n_named_state
        assert x.loc["Unknown","n_cells"]==A.n_unknown_author
        assert int(A.n_unmatched) == N - n_matched
        for label,raw_code in RAW_CODES.items():
            nk, ek = (int(x.loc[label,"n_cells"]),int(x.loc[label,"n_colow"])) if label in x.index else (
                int(A.n_unmatched), E-E_matched)
            if label in x.index:
                assert x.loc[label,"author_raw_codes"]==raw_code
            else:
                assert label=="Unmatched"
            if label=="Unmatched":
                assert (nk,ek)==(N-n_matched,E-E_matched)
            assert 0<=ek<=nk<=N
            code = next(group for group, members in GROUPS.items() if label in members)
            states.append(info | {"category":code,"author_state":label,"author_raw_code":raw_code,
                "n_state":nk,"events_state":ek,"state_event_fraction":ek/nk if nk else np.nan,
                "event_share_of_supported_arm":ek/N,"n_supported_arm":N,"total_events_arm":E,
                "n_matched_arm":n_matched,"matched_events_arm":E_matched,"coverage_fraction":n_matched/N,
                "source_event_counts":loc(p),"source_matching":loc(a),"source_figshare":A.label_source,
                "original_case_locator":A.event_source,"original_event_row":loc(TABLE / "colow_baseline.csv")})
    states = pd.DataFrame(states)
    contributions, wide = [], []
    for key,g in states.groupby(keys,sort=True):
        old = historical.loc[key]
        raw = float(old.original_raw_S_minus_R_pp)
        overview = dict(zip(keys,key)) | {"original_difference_pp":raw,
                    "historical_multistate_status": old.status, "historical_multistate_reason":old.reason,
                    "complete_annotation_assumption":"partial matched author states, all-arm denominator"}
        one = {"S":g[g.arm.eq("S")],"R":g[g.arm.eq("R")]}
        for arm, x in one.items():
            r = x.iloc[0]
            assert x.n_state.sum()==r.n_supported_arm and x.events_state.sum()==r.total_events_arm
            assert x.loc[x.category.ne("unmatched"),"events_state"].sum()==r.matched_events_arm
            for field in ("n_supported_arm","total_events_arm","n_matched_arm","matched_events_arm","coverage_fraction"):
                overview[field.replace("_arm","")+"_"+arm] = r[field]
        for category,names in GROUPS.items():
            row = overview | {"category":category,"author_states":"|".join(names),
                "author_raw_codes":"|".join(RAW_CODES[x] for x in names)}
            for arm,x in one.items():
                keep = x.category.eq(category)
                Nk, Ek = int(x.loc[keep,"n_state"].sum()), int(x.loc[keep,"events_state"].sum())
                row |= {f"n_category_{arm}":Nk,f"events_category_{arm}":Ek,
                        f"category_event_fraction_{arm}":Ek/Nk if Nk else np.nan,
                        f"events_over_all_supported_{arm}":Ek/x.n_supported_arm.iloc[0]}
            val = 100*(row["events_over_all_supported_S"]-row["events_over_all_supported_R"])
            row["contribution_pp"] = val
            contributions.append(row)
        parts = {r["category"]+"_pp":r["contribution_pp"] for r in contributions[-3:]}
        total = sum(parts.values())
        assert abs(total-raw)<1e-10
        overview |= parts | {"contributions_sum_pp":total,"error_pp":total-raw,
                             "source_model_status":loc(m)}
        wide.append(overview)
    result = pd.DataFrame(wide)
    assert len(result)==8
    write(TABLE / "hcmi_fig2_state_arm_counts.csv",states)
    write(TABLE / "hcmi_fig2_contributions.csv",contributions)
    write(TABLE / "hcmi_fig2_donors.csv",result)
    numcols = ["named_pp","author_unclassified_pp","unmatched_pp","original_difference_pp"]
    means = result.groupby("method")[numcols].mean().reset_index()
    means["registered_donors"] = 4
    write(TABLE / "hcmi_fig2_summary.csv",means)
    jwrite(CHECK / "hcmi_qa.json",{"status":"PASS","checked_at":now(),
        "donor_method_positions":len(result),"max_abs_reconstruction_error_pp":float(result.error_pp.abs().max()),
        "all_arms_counts_exact":True,"source_0_of_8_multistate_HOLD":True,"multistate_refit":False})
    log_event("HCMI_Fig2","complete","All 8 observed differences reconstruct from three categories",
              ("statistical-analysis",))
    print(means.to_string(index=False))


if __name__ == "__main__":
    main()
