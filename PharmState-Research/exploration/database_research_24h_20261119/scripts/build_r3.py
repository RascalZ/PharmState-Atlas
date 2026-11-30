from common import *

MAIN_PANEL = {**SIG, "sig-21120": ["5-fu", "CTRP", None]}
BASE = [PDAC, "GSE173278"]
sources = Sources()
for p in [TASK / "方案_冻结.json", REPAIR / "current_repair_release.json",
          REPAIR / "cohort" / "eligibility_errata_20261104.json",
          PILOT / "protocol.json", REFINE / "protocol.json", IND / "protocol.json"]:
    sources.add(p, "frozen eligibility, settings or protocol")

def get(p, role, **kw):
    sources.add(p, role)
    return read(p, **kw)

plan = get(PILOT / "metadata/unit_plan.csv", "registered strata and units")
plan = plan[plan.is_main].copy()
newunits = get(IND / "metadata/units.csv", "two new study baseline units")
units = pd.concat([plan, newunits], ignore_index=True)
assert units.unit_id.is_unique
receipts = get(PILOT / "评分与标签来源清单.csv", "original score and label sources").set_index("unit_id")
nreceipts = get(IVER / "unit_scoring_receipts.csv", "accepted score receipts after count repair").set_index("unit_id")
old_unit = get(PILOT / "tables/label_agreement.csv.gz", "prior per-unit Jaccard rule")
old_unit = old_unit[old_unit.kind.eq("method")].set_index(["unit_id", "signature_id"])
old_donor = get(PILOT / "tables/donor_label_stability.csv", "prior equal-unit donor Jaccard")
old_donor = old_donor[old_donor.kind.eq("method") & old_donor.is_main].set_index(["dataset_id", "donor_id", "signature_id"])
rr = REFINE / "tables/unit_effects.csv"
nr = IVER / "validation_table.csv"
pr = PILOT / "tables/unit_effects_all_planned.csv"
old_m1 = get(rr, "refinement archived unit effects and support")
new_m1 = get(nr, "independent cohort archived unit effects and support")
old_m1 = old_m1[old_m1.cohort.eq("all") & old_m1.model.eq("M1") & old_m1.version.eq(VERSION) & old_m1.program.eq("cycle_program")]
new_full = new_m1[new_m1.cohort.eq("all") & new_m1.model.eq("M1") & new_m1.program.eq("cycle_program")]
new_main = new_full[new_full.version.eq(VERSION)]
pilot_m0 = get(pr, "first-round full unit effects and score/group qualification")
pilot_m0 = pilot_m0[pilot_m0.is_main & pilot_m0.program.eq("cycle_program") & pilot_m0.version.eq(VERSION)]
effects = {
    "M1_old": old_m1.set_index(["unit_id", "signature_id", "method"]),
    "M1_new": new_main.set_index(["unit_id", "signature_id", "method"]),
    "M0_old": pilot_m0.set_index(["unit_id", "signature_id", "method"])
}
assert all(x.index.is_unique for x in effects.values())

def label_input(unit):
    if unit.dataset_id in (GBM, HCMI):
        p = IND / "units" / unit.unit_id / "scores_labels.csv.gz"
        loc = sources.add(p, "archived independent labels/score", nreceipts.loc[unit.unit_id, "labels_sha256"])
        g = get(p.parent / "group_summary.csv", "groupability reason and tail counts").set_index(["signature_id", "method"])
        return read(p, dtype={"cell_id":str}, float_precision="round_trip"), loc, g
    r = receipts.loc[unit.unit_id]
    if pd.isna(r.label_path):
        return None, "", None
    p = Path(r.label_path)
    loc = sources.add(p, "archived first-round labels/score", r.label_sha256)
    if unit.dataset_id != PDAC:
        g = get(p.parent / "group_summary.csv", "prior scoring grouping reason").set_index(["signature_id", "method"])
        return read(p, dtype={"cell_id":str}, float_precision="round_trip"), loc, g
    # The prior Krieger score is already in the long-format source label table.
    src = read(p, dtype={"cell_id":str}, float_precision="round_trip")
    src = src[src.tail_fraction.eq(.25)]
    assert not src.duplicated(["cell_id", "signature_id", "method"]).any()
    stacks = []
    for method in METHODS:
        f = src.loc[src.method.eq(method),
                    ["cell_id", "signature_id", "continuous_score", "predicted_label", "label_reason"]]
        stacks.append(f.rename(columns={"continuous_score":method, "predicted_label":method+"_label",
                                        "label_reason":method+"_label_reason"}))
    out = stacks[0].merge(stacks[1], on=["cell_id", "signature_id"], how="outer", validate="one_to_one")
    return out, loc, None

unit_rows, steps, technical, oldqa = [], [], [], []
for un in units.itertuples(index=False):
    ds, uid = un.dataset_id, un.unit_id
    panel = MAIN_PANEL if ds in BASE else SIG
    label, label_loc, gtab = label_input(un)
    if label is not None:
        assert not label.duplicated(["cell_id","signature_id"]).any()
    for sid, (drug, source, expected) in panel.items():
        v = {
            "dataset_id":ds, "stratum":un.stratum, "donor_id":un.donor_id, "unit_id":uid,
            "gsm":un.gsm, "registered_cells":int(un.n_cells), "signature_id":sid, "drug":drug,
            "signature_source":source, "program":"cycle_program", "version":VERSION,
            "effect_definition":"M0_full unadjusted" if sid=="sig-21120" else "M1 depth-adjusted",
            "expected_direction":expected, "labels_source":label_loc,
            "effect_source":diskpath(pr if sid=="sig-21120" else nr if ds in (GBM,HCMI) else rr),
            "label_status":"MISSING_OR_NOT_SCORED", "both_finite":0, "label_axis_n":0,
        }
        if label is not None:
            ls = label[label.signature_id.eq(sid)]
            if len(ls):
                assert len(ls)==un.n_cells, (uid,sid,len(ls),un.n_cells)
                both = np.isfinite(ls[METHODS[0]]) & np.isfinite(ls[METHODS[1]])
                v["both_finite"] = int(both.sum())
                v["label_axis_n"] = len(ls)
                v["label_status"] = "BOTH_FINITE" if both.any() else "NO_SHARED_FINITE"
                for arm in ("S","R"):
                    hits = [ls[m+"_label"].eq("pred_"+arm) & both for m in METHODS]
                    union = int((hits[0]|hits[1]).sum())
                    inter = int((hits[0]&hits[1]).sum())
                    v[f"{arm}_union"], v[f"{arm}_intersection"] = union, inter
                    v[f"{arm}_jaccard"] = inter/union if union else np.nan
                for meth in METHODS:
                    lab = ls[meth+"_label"].fillna("no_label")
                    finite = np.isfinite(ls[meth])
                    for col, val in {
                        "finite":finite.sum(), "only_this_method_finite":(finite&~both).sum(),
                        "distinct":ls.loc[finite,meth].nunique(), "no_finite":(~finite).sum(),
                        "S":lab.eq("pred_S").sum(),"R":lab.eq("pred_R").sum(),
                        "boundary":lab.eq("boundary_tie").sum(),"middle":lab.eq("middle").sum(),
                        "unclassified_finite":(finite&~lab.isin(["pred_S","pred_R","middle","boundary_tie"])).sum()
                    }.items():
                        v[meth+"_"+col]=int(val)
                    v[meth+"_S_on_common"]=int((lab.eq("pred_S")&both).sum())
                    v[meth+"_R_on_common"]=int((lab.eq("pred_R")&both).sum())
                    v[meth+"_group_status"]="groupable" if min(v[meth+"_S"],v[meth+"_R"])>=100 else "grouping_HOLD"
                    if gtab is not None and (sid,meth) in gtab.index:
                        gs=gtab.loc[(sid,meth)]
                        for x,y in (("n_finite","finite"),("n_S","S"),("n_R","R"),("n_boundary","boundary")):
                            assert int(gs[x])==v[meth+"_"+y], (uid,sid,meth,x)
                        # Persist pre-serialization unique-score count for eligibility and the parsed count for QA.
                        v[meth+"_distinct_from_saved_scores"]=v[meth+"_distinct"]
                        v[meth+"_distinct"]=int(gs.n_distinct)
                        v[meth+"_group_status"]=gs.status
        key = "M0_old" if sid=="sig-21120" else "M1_new" if ds in (GBM,HCMI) else "M1_old"
        et = effects[key]
        for meth in METHODS:
            found=(uid,sid,meth) in et.index
            rec=et.loc[(uid,sid,meth)] if found else pd.Series(dtype=object)
            value=rec.get("S_minus_R" if key=="M0_old" else "effect",np.nan)
            why=rec.get("reason",rec.get("status",""))
            if pd.isna(value) and (not found or pd.isna(why) or why==""):
                why=getattr(un,"pre_score_hold","")
                if pd.isna(why) or not why:
                    why="no_archived_outcome_for_selected_unit"
            v[meth+"_effect"]=value
            v[meth+"_effect_status"]="ESTIMABLE" if pd.notna(value) else "HOLD"
            v[meth+"_hold_reason"]=why if pd.isna(value) and pd.notna(why) else ""
            for arm in ("S","R"):
                v[meth+"_effect_support_"+arm]=rec.get("n_"+arm if key=="M0_old" else "n_support_"+arm,np.nan)
            v[meth+"_effect_plan_id"]=rec.get("plan_id","") or ""
            if sid=="sig-21120":
                tech_cols=["n_finite","n_S","n_R","mean_S","mean_R","sd_S","sd_R","continuous_rho","status"]
                technical.append({
                    "dataset_id":ds,"donor_id":un.donor_id,"unit_id":uid,"method":meth,"signature_id":sid,
                    "registered_cells":un.n_cells,"model":"M0_full","effect":value,
                    **{k:rec.get(k,np.nan) for k in tech_cols},
                    "effect_source":diskpath(pr)
                })
            if ds==GBM:
                assert found, (uid,sid,meth)
                assert v[meth+"_finite"]==rec.n_original_finite
                grouped=v[meth+"_group_status"]=="groupable"
                reason=v[meth+"_hold_reason"]
                if v[meth+"_finite"]<400:
                    fail="finite_scores_lt400"
                elif v[meth+"_distinct"]<4:
                    fail="distinct_scores_lt4"
                elif not grouped:
                    fail="strict_tail_grouping"
                elif min(rec.n_complete_S,rec.n_complete_R)<100:
                    fail="complete_case_tails"
                elif "D_empty_common_interval" in reason:
                    fail="empty_depth_interval"
                elif min(rec.n_support_S,rec.n_support_R)<100:
                    fail="after_depth_trim_tail_lt100"
                elif "joint_bin_overlap_insufficient" in reason:
                    fail="mixed_depth_bins"
                elif pd.isna(value):
                    fail="design_or_outcome"
                else:
                    fail="none"
                steps.append({
                    "dataset_id":ds,"donor_id":un.donor_id,"unit_id":uid,"gsm":un.gsm,
                    "signature_id":sid,"drug":drug,"signature_source":source,"method":meth,
                    "version":VERSION,"model":"M1","registered_cells":un.n_cells,
                    "n_finite":v[meth+"_finite"],"n_distinct":v[meth+"_distinct"],
                    "n_boundary":v[meth+"_boundary"],"groupable":grouped,"group_status":v[meth+"_group_status"],
                    "first_failed_step":fail,"effect":value,"effect_status":v[meth+"_effect_status"],
                    "hold_reason":reason,"source_file":diskpath(nr),
                    **{k:rec[k] for k in ["plan_id","n_original_S","n_original_R","n_complete_S","n_complete_R",
                       "n_support_S","n_support_R","D_S05","D_R05","D_S95","D_R95","D_low","D_high",
                       "n_mixed_S","n_mixed_R","fraction_mixed_S","fraction_mixed_R",
                       "design_rank","design_columns","scaled_kappa","G_residual_fraction"]}
                })
        v["n_methods_groupable"]=sum(v.get(m+"_group_status")=="groupable" for m in METHODS)
        v["effect_pair_comparable"]=all(pd.notna(v[m+"_effect"]) for m in METHODS)
        if (uid,sid) in old_unit.index:
            hist=old_unit.loc[(uid,sid)]
            v["prior_overlap_status"]=hist.status
            for a in ("S","R"):
                v[f"prior_{a}_jaccard"]=hist[f"{a}_jaccard"]
                if pd.notna(hist[f"{a}_jaccard"]):
                    delta=abs(v[f"{a}_jaccard"]-hist[f"{a}_jaccard"])
                    assert delta<1e-12 and v["both_finite"]==hist.n_common, (uid,sid,a,delta)
                    oldqa.append({"unit_id":uid,"signature_id":sid,"arm":a,"abs_diff":delta,"n_common":v["both_finite"]})
        unit_rows.append(v)

uf = pd.DataFrame(unit_rows)
write("r3_unit_pairs.csv",uf)
write("r3_overlap_archive_reconciliation.csv",oldqa,CHECK)
dfrows = []
for (ds, donor, sid), a in uf.groupby(["dataset_id","donor_id","signature_id"], sort=False):
    first=a.iloc[0]
    paired=a[a.effect_pair_comparable]
    compare=a[a.n_methods_groupable.eq(2)]
    q={"dataset_id":ds,"stratum":first.stratum,"donor_id":donor,"signature_id":sid,
       "drug":first.drug,"signature_source":first.signature_source,"program":"cycle_program",
       "version":VERSION,"effect_definition":first.effect_definition,"expected_direction":first.expected_direction,
       "n_units_planned":len(a),"n_units_with_both_label_groups":len(compare),
       "n_units_with_both_effects":len(paired),"unit_ids":"|".join(a.unit_id),
       "paired_effect_unit_ids":"|".join(paired.unit_id), "shared_finite_across_groupable_units":int(compare.both_finite.sum()),
       "effect_source":first.effect_source,"unit_trace":"tables/r3_unit_pairs.csv"}
    for meth in METHODS:
        col=meth+"_effect"
        q[col+"_own_units"]=a[col].mean()
        q[col+"_paired_units"]=paired[col].mean()
        q[meth+"_n_units_estimable"]=int(a[col].notna().sum())
        q[meth+"_effect_support_S_own_units"]=a.loc[a[col].notna(),meth+"_effect_support_S"].sum(min_count=1)
        q[meth+"_effect_support_R_own_units"]=a.loc[a[col].notna(),meth+"_effect_support_R"].sum(min_count=1)
        q[meth+"_effect_support_S_paired_units"]=paired[meth+"_effect_support_S"].sum(min_count=1)
        q[meth+"_effect_support_R_paired_units"]=paired[meth+"_effect_support_R"].sum(min_count=1)
        q[meth+"_hold_reasons"]=" | ".join(f"{x.unit_id}:{x[meth+'_hold_reason']}" for _,x in a.iterrows() if x[meth+"_hold_reason"])
    for arm in ("S","R"):
        col=arm+"_jaccard"
        q[arm+"_Jaccard_equal_unit"]=compare[col].mean()
        q[arm+"_Jaccard_paired_effect_units"]=paired[col].mean()
        q[arm+"_Jaccard_n_units"]=int(compare[col].notna().sum())
        hist=(ds,donor,sid)
        q[arm+"_Jaccard_archive"]=old_donor.loc[hist,"mean_unit_"+arm+"_jaccard"] if hist in old_donor.index else np.nan
        if pd.notna(q[arm+"_Jaccard_archive"]):
            assert abs(q[arm+"_Jaccard_equal_unit"]-q[arm+"_Jaccard_archive"])<1e-12
    vals=[q[m+"_effect_paired_units"] for m in METHODS]
    q["paired_direction"]="HOLD" if len(paired)==0 else "both_positive" if min(vals)>0 else "both_negative" if max(vals)<0 else "different_or_zero"
    dfrows.append(q)
donor=pd.DataFrame(dfrows)
write("r3_donor_pairs.csv",donor)
write("five_fu_donor_pairs.csv",donor[donor.signature_id.eq("sig-21120")])
write("five_fu_unit_technical.csv",technical)
write("new_gbm_support_steps.csv",steps)

summary=[]
for key,a in donor.groupby(["dataset_id","signature_id","drug","signature_source","effect_definition"],sort=False):
    for method in METHODS:
        vf=a[method+"_effect_own_units"]
        vp=a[method+"_effect_paired_units"]
        j=a.loc[a.paired_direction.isin(["both_positive","both_negative"])]
        summary.append(dict(zip(["dataset_id","signature_id","drug","signature_source","effect_definition"],key),
            method=method,registered_donors=len(a),**signs(vf),n_both_estimable=len(a[a.n_units_with_both_effects.gt(0)]),
            n_both_same_direction=len(j),expected_sign=a.expected_direction.iloc[0],
            n_expected=int((np.sign(vf)==a.expected_direction.iloc[0]).sum()),
            paired_effect_mean=vp.mean(),paired_effect_min=vp.min(),paired_effect_max=vp.max(),
            same_direction_S_Jaccard_median=j.S_Jaccard_paired_effect_units.median(),
            same_direction_S_Jaccard_min=j.S_Jaccard_paired_effect_units.min(),
            same_direction_S_Jaccard_max=j.S_Jaccard_paired_effect_units.max(),
            same_direction_R_Jaccard_median=j.R_Jaccard_paired_effect_units.median(),
            same_direction_R_Jaccard_min=j.R_Jaccard_paired_effect_units.min(),
            same_direction_R_Jaccard_max=j.R_Jaccard_paired_effect_units.max()))
sf=pd.DataFrame(summary)
write("r3_study_summary.csv",sf)
gbm=pd.DataFrame(steps)
out=[]
for (sid,m),a in gbm.groupby(["signature_id","method"]):
    out.append({"signature_id":sid,"drug":a.drug.iloc[0],"method":m,
                "registered":len(a),"any_finite":a.n_finite.gt(0).sum(),
                "finite_at_least_400":a.n_finite.ge(400).sum(),"grouped":a.groupable.sum(),
                "complete_both_ge100":(a[["n_complete_S","n_complete_R"]].min(axis=1)>=100).sum(),
                "depth_both_ge100":(a[["n_support_S","n_support_R"]].min(axis=1)>=100).sum(),
                "estimable":a.effect.notna().sum(),
                "estimable_donors":"|".join(a.loc[a.effect.notna(),"donor_id"])})
write("new_gbm_support_summary.csv",out)

# Preserve the deliberately distinct R3 and R4 sensitivities for the database question.
bpath=BINARY / "tables/共现二元模型_64项逐供者结果及诊断.csv"
bh=get(bpath,"archived joint-low binary diagnostic, fixed plus reduced")
oh=bh[bh.signature_id.eq(OX)] if "signature_id" in bh.columns else bh
rows=[]
for (did,m), a in new_full[new_full.dataset_id.eq(HCMI) & new_full.signature_id.eq(OX)].groupby(["donor_id","method"]):
    assert len(a)==2
    av=a.set_index("version")
    b=oh[oh.dataset_id.eq(HCMI)&oh.donor_id.eq(did)&oh.method.eq(m)].set_index("variant")
    assert len(b)==2
    for version,vn,bn in [("complete",VERSION,"fixed_full"),("reduced",REDUCED,"exclusive3_remove_all11")]:
        rows.append({"dataset_id":HCMI,"donor_id":did,"method":m,"signature_id":OX,"drug":"oxaliplatin","signature_source":"CTRP",
            "comparison_version":version,"r3_gene_version":vn,"r4_gene_version":bn,"r3_cycle_M1":av.loc[vn,"effect"],
            "r3_S":av.loc[vn,"n_support_S"],"r3_R":av.loc[vn,"n_support_R"],
            "r4_logit_S_R_pp":100*b.loc[bn,"standardized_difference"],"r4_S":b.loc[bn,"n_S"],"r4_R":b.loc[bn,"n_R"],
            "r4_events_S":b.loc[bn,"n_event_S"],"r4_events_R":b.loc[bn,"n_event_R"],
            "r4_fit_status":b.loc[bn,"fit_status"],"r3_source":diskpath(nr),"r4_source":diskpath(bpath)})
write("hcmi_cycle_and_colow_versions.csv",rows)
write("prior_p100_method_difference.csv",oh[oh.donor_id.str.endswith("::p100") & oh.variant.eq("fixed_full")])
write("r1_study_qualification.csv",get(LATEST/"revised/tables/Table1_数据资格与研究分母.csv","most recent seven-study eligibility and 0110 boundary"))
write("prior_six_drugs_cycle.csv",get(BINARY/"tables/R3_首轮六药周期完整表.csv","existing six-drug unadjusted evidence"))
write("prior_0_of_24.csv",get(PILOT/"tables/all24_observation_qualification.csv","preserved initial decision family"))
write("prior_0_of_9.csv",get(REFINE/"额外状态候选判定.csv","preserved incremental decision family"))
write("prior_loo.csv",get(REFINE/"供者留一汇总.csv","preserved leave-one donor sensitivity"))
sources.save("r3_input_hashes.csv")
jwrite(CHECK/"r3_complete.json",{
 "time_utc":now(),"status":"TECHNICAL_PASS","unit_pair_rows":len(uf),"donor_pair_rows":len(donor),
 "unit_overlap_checks":len(oldqa),"gbm_support_rows":len(gbm),
 "registered_donors_by_study":units.groupby("dataset_id").donor_id.nunique().to_dict(),
 "unique_0110_histology":"Adenocarcinoma, NOS (8140/3)",
 "study_roles":"archived, see qualification table", "all_scores_groups_m1_reused":True,
 "jaccard_basis":"finite for both on original cell axis, no regrouping",
})
print("R3 unit/donor/GBM rows",len(uf),len(donor),len(gbm),flush=True)
