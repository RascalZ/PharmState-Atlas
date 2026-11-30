"""Summaries with fixed donor/region pairing and equal weights within material."""
from collections import defaultdict
from statistics import mean

from prepare_inputs import OUT, POSITIONS, csv_to, read_csv, read_json, save_json

METHODS = ("ucell_signed","bcs")
VERSIONS = ("164","312")
MATERIALS = ("tissue","explant")
PRIMARY_ROLES = {"primary_representative","primary_candidate","archived_numbered_explant"}
HOLD = "HOLD"


def number(row, name):
    value = row[name]
    return float(value) if value not in ("", None) else None


def eligible(rows):
    return bool(rows) and all(r["status"]=="eligible_support" for r in rows)


def sign(x):
    if x is None:
        return HOLD
    return "negative" if x<0 else "positive" if x>0 else "zero"


def near_zero(x):
    return x is not None and 0 < abs(x) < .01


def summarize_position(measures, expected, role, version):
    by_id={r["gsm"]:r for r in measures if r["version"]==version}
    rows=[by_id[gsm] for gsm in expected]
    ok=eligible(rows)
    effect=mean(float(r["estimate"]) for r in rows) if ok else None
    fallback=sorted({f'{r["gsm"]}:{r["earliest_failed_stage"]}({r["reason"]})'
                     for r in measures if r["version"]==version and r["analysis_role"] in PRIMARY_ROLES
                       and r["status"]!="eligible_support"})
    reasons = [f'{r["gsm"]}:{r["reason"]}' for r in rows if r["status"]!="eligible_support"]
    return {
        "scope":role,"estimate":effect,"direction":sign(effect),
        "near_zero":near_zero(effect),"status":"ESTIMABLE" if ok else HOLD,
        "used_GSMs":"|".join(expected) if ok else "",
        "candidate_GSMs":"|".join(expected),
        "n_used_units":len(rows) if ok else 0,
        "support_high_sum":sum(int(r["support_high"]) for r in rows) if ok else None,
        "support_low_sum":sum(int(r["support_low"]) for r in rows) if ok else None,
        "support_by_GSM":" | ".join(f'{r["gsm"]} {r["support_high"]}/{r["support_low"]}' for r in rows),
        "reason":" | ".join(reasons or fallback) if not ok else "",
    }


def verdict(tissue, explant):
    if any(v is None for v in tissue+explant):
        return HOLD
    if all(v<0 for v in tissue+explant):
        return "both_materials_both_methods_negative"
    if all(v<0 for v in explant) and all(v>0 for v in tissue):
        return "tissue_positive_both_methods"
    if any(v==0 for v in tissue+explant):
        return "exact_zero_in_at_least_one_method"
    return "direction_mixed"


def row_key(donor,region,material,method,version,scope):
    return donor,region,material,method,version,scope


def aggregate():
    assert read_json(OUT/"checks/fit_done.json")["status"]=="ESTIMATION_FINISHED"
    unit_rows=read_csv(OUT/"tables/03_unit_effects.csv")
    groups=defaultdict(list)
    for r in unit_rows:
        groups[r["donor"],int(r["region"]),r["material"]].append(r)

    areas={}
    used={}
    for donor,region in POSITIONS:
        for material in MATERIALS:
            rows=groups[donor,region,material]
            clean=[r for r in rows if r["analysis_role"] in PRIMARY_ROLES]
            per_method={
                method:sorted(r["gsm"] for r in clean if r["version"]=="164" and r["method"]==method
                              and r["status"]=="eligible_support")
                for method in METHODS
            }
            both=sorted(set(per_method[METHODS[0]]) & set(per_method[METHODS[1]]))
            used[donor,region,material]=both
            for method in METHODS:
                slice_=[r for r in rows if r["method"]==method]
                for version in VERSIONS:
                    for scope, rosters in (("common_units",both),("method_specific",per_method[method])):
                        key=row_key(donor,region,material,method,version,scope)
                        evidence=dict(donor=donor,region=region,material=material,method=method,version=version)
                        areas[key]=evidence | summarize_position(slice_,rosters,scope,version)
    csv_to(OUT/"tables/05_region_effects.csv",list(areas.values()))

    pairs=[]
    for donor,region in POSITIONS:
        record={"donor":donor,"region":region,
                "tissue_candidate_GSMs":"|".join(POSITIONS[donor,region]),
                "tissue_common_GSMs":"|".join(used[donor,region,"tissue"]),
                "explant_common_GSMs":"|".join(used[donor,region,"explant"])}
        for version in VERSIONS:
            effects={material:[] for material in MATERIALS}
            for method in METHODS:
                for material in MATERIALS:
                    leaf=areas[row_key(donor,region,material,method,version,"common_units")]
                    label=f"{material}_{method}_{version}"
                    effects[material].append(leaf["estimate"])
                    record[label]=leaf["estimate"]
                    record[label+"_near_zero"]=leaf["near_zero"]
                    record[label+"_high"]=leaf["support_high_sum"]
                    record[label+"_low"]=leaf["support_low_sum"]
                    record[label+"_reason"]=leaf["reason"]
            record[f"pair_{version}"]=verdict(effects["tissue"],effects["explant"])
        for method in METHODS:
            rows=[areas[row_key(donor,region,material,method,"164","method_specific")] for material in MATERIALS]
            record[f"{method}_alone_pair_164"]=all(r["status"]=="ESTIMABLE" for r in rows)
        pairs.append(record)
    csv_to(OUT/"tables/05_paired_regions.csv",pairs)

    method_rows=[]
    for donor,region in POSITIONS:
        for method in METHODS:
            record=next(p for p in pairs if p["donor"]==donor and p["region"]==region)
            a, b = (areas[row_key(donor,region,m,method,"164","method_specific")] for m in MATERIALS)
            method_rows.append({
                "donor":donor,"region":region,"method":method,"common_pair":record["pair_164"]!=HOLD,
                "method_specific_pair":a["status"]==b["status"]=="ESTIMABLE",
                "tissue_GSMs":a["used_GSMs"],"tissue_estimate":a["estimate"],"tissue_high":a["support_high_sum"],
                "tissue_low":a["support_low_sum"],"tissue_reason":a["reason"],
                "explant_GSMs":b["used_GSMs"],"explant_estimate":b["estimate"],"explant_high":b["support_high_sum"],
                "explant_low":b["support_low_sum"],"explant_reason":b["reason"],
            })
    csv_to(OUT/"tables/05_method_specific_pairs.csv",method_rows)

    donor_rows=[]
    for donor in dict.fromkeys(d for d,_ in POSITIONS):
        rs=[p for p in pairs if p["donor"]==donor]
        both=[p for p in rs if p["pair_164"]!=HOLD]
        supported=[p for p in both if p["pair_164"]=="both_materials_both_methods_negative"]
        reversed_=[p for p in both if p["pair_164"]=="tissue_positive_both_methods"]
        mixed=[p for p in both if p not in supported+reversed_]
        row={"donor":donor,"n_common_positions":len(both),"n_both_negative":len(supported),
             "n_reverse_both_methods":len(reversed_),"n_mixed_or_zero":len(mixed),"n_HOLD":2-len(both),
             "region1":rs[0]["pair_164"],"region2":rs[1]["pair_164"]}
        row["donor_coverage_class"]="two_regions_evaluable" if len(both)==2 else "only_one_region_evaluable" if both else "no_common_region"
        for method in METHODS:
            for material in MATERIALS:
                row[f"{material}_{method}_mean_over_paired_regions"]=mean(p[f"{material}_{method}_164"] for p in both) if both else None
        donor_rows.append(row)
    csv_to(OUT/"tables/06_donor_summary.csv",donor_rows)
    donors_with_pairs=[r for r in donor_rows if r["n_common_positions"]>0]
    donor_equal=[]
    for method in METHODS:
        donor_equal.append({"method":method,"n_donors":len(donors_with_pairs),
            **{m+"_own_support_equal_donor_mean":
               mean(r[f"{m}_{method}_mean_over_paired_regions"] for r in donors_with_pairs) if donors_with_pairs else None
               for m in MATERIALS}})
    csv_to(OUT/"tables/06_equal_donor_descriptive_means.csv",donor_equal)

    leave=[]
    for p in pairs:
        donor,region=p["donor"],p["region"]
        if p["pair_164"]==HOLD:
            continue
        for material in MATERIALS:
            initial=used[donor,region,material]
            if len(initial)<2:
                continue
            for removed in initial:
                remaining=[gsm for gsm in initial if gsm!=removed]
                for version in VERSIONS:
                    for method in METHODS:
                        leaf=summarize_position([r for r in groups[donor,region,material] if r["method"]==method],
                                                remaining,"leave_one",version)
                        prefix=f"{material}_{method}_{version}"
                        leave.append({"donor":donor,"region":region,"material":material,"method":method,"version":version,
                          "excluded_GSM":removed,"remaining_GSMs":"|".join(remaining),
                          "estimate":leaf["estimate"],"original_mean":p[prefix],"status":leaf["status"],
                          "direction_changed":leaf["direction"]!=sign(p[prefix])})
    if leave:
        csv_to(OUT/"tables/06_leave_one_unit.csv",leave)

    alternate=[]
    p=next(p for p in pairs if p["donor"]=="JK125" and p["region"]==1)
    rows=groups["JK125",1,"tissue"]
    for version in VERSIONS:
        allowed=eligible([r for r in rows if r["gsm"]=="GSM5264681" and r["version"]==version])
        for method in METHODS:
            row=next(r for r in rows if r["gsm"]=="GSM5264681" and r["method"]==method and r["version"]==version)
            beta=number(row,"estimate")
            alternate.append({"donor":"JK125","region":1,"primary_GSM":"GSM5264680","alternate_GSM":row["gsm"],
                "version":version,"method":method,"alternate_eligible_both_methods":allowed,
                "primary_estimate":p[f"tissue_{method}_{version}"],
                "alternate_estimate":beta,"alternate_status":row["status"],
                "alternate_support_high":row["support_high"],"alternate_support_low":row["support_low"],
                "alternate_reason":row["reason"],"direction":sign(beta),"near_zero":near_zero(beta)})
    csv_to(OUT/"tables/06_alternate_library.csv",alternate)

    for path, label in [
        ("04_cross_material_depth_unit_effects.csv","common_depth"),
        ("04_malignant_first_unit_effects.csv","malignant_first"),
    ]:
        outcomes=read_csv(OUT/"tables"/path)
        by=defaultdict(list)
        for r in outcomes:
            by[r["donor"],int(r["region"]),r["method"]].append(r)
        summary=[]
        for (donor,region,method), records in sorted(by.items()):
            both=all(r["status"] in ("ESTIMABLE","eligible_support") for r in records)
            result={m:mean(float(r["estimate"]) for r in records if r["material"]==m) if both else None for m in MATERIALS}
            summary.append({"donor":donor,"region":region,"method":method,"status":"ESTIMABLE" if both else HOLD,
                "tissue_estimate":result["tissue"],"explant_estimate":result["explant"],
                "tissue_minus_explant":result["tissue"]-result["explant"] if both and label=="common_depth" else None,
                "support_high_low_by_GSM":" | ".join(f'{r["gsm"]} {r["support_high"]}/{r["support_low"]}' for r in records),
                "reason":" | ".join(f'{r["gsm"]}:{r["reason"]}' for r in records if r["reason"])})
        if summary:
            csv_to(OUT/"tables"/f"06_{label}_summary.csv",summary)

    now=[p for p in pairs if p["pair_164"]!=HOLD]
    counts={
        "planned_donors":len(donor_rows),"planned_positions":len(pairs),
        "common_eligible_donors":len(donors_with_pairs),"common_eligible_positions":len(now),
        "both_negative_positions":sum(p["pair_164"]=="both_materials_both_methods_negative" for p in now),
        "reverse_positions":sum(p["pair_164"]=="tissue_positive_both_methods" for p in now),
        "mixed_or_zero_positions":sum(p["pair_164"] in ("exact_zero_in_at_least_one_method","direction_mixed") for p in now),
        "common_hold_positions":len(pairs)-len(now),
        "method_specific_only_positions":sum(p["pair_164"]==HOLD and any(p[f"{m}_alone_pair_164"] for m in METHODS) for p in pairs),
        "same_312_verdict_positions":sum(p["pair_312"]==p["pair_164"] for p in now),
        "leave_one_rows":len(leave),
        "leave_one_direction_changes":sum(r["direction_changed"] for r in leave),
        "near_zero_164_common_region_estimates":sum(
            p[f"{a}_{m}_164_near_zero"] for a in MATERIALS for m in METHODS for p in now
        ),
    }
    save_json(OUT/"checks/summaries.json",counts)
    print("SUMMARY",counts,flush=True)
    return pairs, donor_rows


if __name__=="__main__":
    aggregate()
