"""Normalize archived and new unit evidence, retaining all planned donor positions."""
from context import *
from itertools import product

UKEY = ["dataset_id","unit_id","donor_id","signature_id"]
VKEY = UKEY+["version","method"]
HIST = PRIOR/"tables/r3_unit_pairs.csv"
HIST_DON = PRIOR/"tables/r3_donor_pairs.csv"
M1_OLD = REFINE/"tables/unit_effects.csv"
M1_IND = IND/"results_20261113/validation_table.csv"
FRESH = TABLE/"crc_unit_effects.csv"
GSE214_M1 = PRIOR/"tables/independent_cycle_effects.csv"
GSE214_OVERLAP = PRIOR/"tables/independent_donor_pairs.csv"


def positions(path):
    v = read(path)
    v = v[v.program.eq("cycle_program") & v.model.eq("M1") & v.cohort.eq("all")]
    return v.set_index(VKEY,verify_integrity=True)


def exact_units(plan):
    sids = plan["signatures"]
    original = read(HIST)
    original = original[original.dataset_id.isin(STUDIES[:4]) & original.signature_id.isin(sids)]
    assert not original.duplicated(UKEY).any()
    rows = []
    membership = []
    old,new,ext,crc = map(positions,(M1_OLD,M1_IND,GSE214_M1,FRESH))
    sources = [HIST,M1_OLD,M1_IND,GSE214_M1,FRESH,HIST_DON,GSE214_OVERLAP]
    for a in original.itertuples(index=False):
        ref = old if a.dataset_id in (PDAC,GBM) else new
        src = M1_OLD if a.dataset_id in (PDAC,GBM) else M1_IND
        info = {k:getattr(a,k) for k in UKEY}
        base_row = info|{"gsm":a.gsm,"registered_n":a.registered_cells,
                         "labels_source":a.labels_source,"membership_source":loc(HIST)}
        membership.append(base_row|{
            "both_finite":a.both_finite, "both_groupable":a.n_methods_groupable==2,
            **{arm+"_"+k:getattr(a,arm+"_"+k) for arm,k in product(("S","R"),("intersection","union","jaccard"))}})
        for v,m in product(plan["versions"],METHODS):
            key = tuple(info.values())+(v,m)
            actual = ref.loc[key] if key in ref.index else None
            if v==VERSION:
                assert actual is not None
                past = getattr(a,m+"_effect")
                assert (pd.isna(past) and pd.isna(actual.effect)) or abs(past-actual.effect)<1e-12
                for arm in ("S","R"):
                    val = getattr(a,m+"_effect_support_"+arm)
                    check = actual["n_support_"+arm]
                    assert (pd.isna(val) and pd.isna(check)) or val==check
            rows.append(make_row(base_row,v,m,actual,src,
                                 group_status=getattr(a,m+"_group_status"),
                                 center=getattr(a,m+"_middle"),
                                 boundary=getattr(a,m+"_boundary"),
                                 unclassified=getattr(a,m+"_unclassified_finite")))
    g = read(PRIOR/"tables/independent_scoring_groups.csv").set_index(
        ["unit_id","signature_id","method"],verify_integrity=True)
    sources.extend([PRIOR/"tables/independent_scoring_groups.csv",PRIOR/"tables/independent_unit_qualification.csv"])
    q = read(PRIOR/"tables/independent_unit_qualification.csv").set_index("unit_id",verify_integrity=True)
    for a in read(GSE214_OVERLAP).itertuples(index=False):
        info = {k:getattr(a,k) for k in UKEY}
        assert a.dataset_id=="GSE214295"
        origin = q.loc[a.unit_id]
        base_row = info|{"gsm":a.gsm,"registered_n":a.registered_cells,
            "labels_source":loc(PRIOR/origin.case_file),"membership_source":loc(GSE214_OVERLAP)}
        membership.append(base_row|{
            "both_finite":a.shared_finite_across_groupable_units,"both_groupable":True,
            **{arm+"_"+k:getattr(a,arm+"_"+k) for arm,k in product(("S","R"),("intersection","union"))},
            "S_jaccard":a.S_Jaccard_equal_unit,"R_jaccard":a.R_Jaccard_equal_unit})
        for v,m in product(plan["versions"],METHODS):
            key = tuple(info.values())+(v,m)
            actual = ext.loc[key]
            if v==VERSION:
                assert abs(actual.effect-getattr(a,m+"_effect_own_units"))<1e-12
            group = g.loc[a.unit_id,a.signature_id,m]
            rows.append(make_row(base_row,v,m,actual,GSE214_M1,group.status,
                                 group.n_finite-group.n_boundary-group.n_S-group.n_R,group.n_boundary))
    q = read(TABLE/"crc_input_qualification.csv")
    scored = read(INPUT/"crc_scored_units.csv").set_index("unit_id",verify_integrity=True)
    j = read(TABLE/"crc_overlap_units.csv").set_index(["unit_id","signature_id"],verify_integrity=True)
    gs = read(TABLE/"crc_scoring_groups.csv").set_index(
        ["unit_id","signature_id","method"],verify_integrity=True)
    sources.extend([TABLE/"crc_input_qualification.csv",TABLE/"crc_overlap_units.csv",TABLE/"crc_scoring_groups.csv"])
    for u in q.itertuples(index=False):
        for s in sids:
            src = scored.loc[u.unit_id,"case_file"]
            info = {"dataset_id":CRC,"unit_id":u.unit_id,"donor_id":u.donor_id,"signature_id":s}
            base_row = info|{"gsm":u.gsm_GEX,"registered_n":getattr(u,"nuclei_native",np.nan),
                             "labels_source":loc(TASK/src) if pd.notna(src) else "",
                             "membership_source":loc(TABLE/"crc_overlap_units.csv")}
            jkey = (u.unit_id,s)
            jrow = j.loc[jkey].to_dict() if jkey in j.index else {}
            membership.append(base_row|{
                "both_finite":jrow.get("both_finite",np.nan),"both_groupable":jrow.get("both_groupable",False),
                **{a+"_"+k:jrow.get(a+"_"+k,np.nan) for a,k in product(("S","R"),("intersection","union","jaccard"))}})
            for v,m in product(plan["versions"],METHODS):
                gk = (u.unit_id,s,m)
                group = gs.loc[gk].to_dict() if gk in gs.index else {}
                key = tuple(info.values())+(v,m)
                rows.append(make_row(base_row,v,m,crc.loc[key],FRESH,group.get("status"),
                                     group.get("n_middle"),group.get("n_boundary"),
                                     group.get("n_unclassified_finite")))
    models = pd.DataFrame(rows)
    ov = pd.DataFrame(membership)
    assert len(models)==996 and len(ov)==249
    assert not models.duplicated(VKEY).any() and not ov.duplicated(UKEY).any()
    for arm in ("S","R"):
        ok = ov[arm+"_union"].gt(0)
        np.testing.assert_allclose(ov.loc[ok,arm+"_jaccard"],
            ov.loc[ok,arm+"_intersection"]/ov.loc[ok,arm+"_union"],atol=1e-12,rtol=0)
    ov["membership_status"] = np.select([ov.both_groupable,ov.both_finite.isna()],
                                       ["ELIGIBLE","HOLD_NO_LABELS"],default="HOLD_ORIGINAL_GROUPING")
    data = models.merge(ov[UKEY+["both_finite","both_groupable","membership_status","S_intersection","S_union","S_jaccard",
                                "R_intersection","R_union","R_jaccard"]],on=UKEY,validate="many_to_one")
    data["drug"] = data.signature_id.map({s:d["drug"] for s,d in sids.items()})
    data["signature_source"] = data.signature_id.map({s:d["source"] for s,d in sids.items()})
    data["expected_direction"] = data.signature_id.map({s:d["prior_direction"] for s,d in sids.items()})
    data["measured_units"] = "mean log1p(CP10k)"
    data["absolute_effect"] = data.effect.abs()
    conditions = [data.effect.isna(),data.effect.eq(0),np.sign(data.effect).eq(data.expected_direction)]
    data["direction"] = np.select(conditions,["HOLD","zero","same"],default="opposite")
    data["near_zero"] = data.effect.notna() & data.effect.abs().lt(.01)
    return data,ov,sources


def make_row(id_info,v,m,model,source,group_status=None,center=None,boundary=None,unclassified=None):
    base = id_info|{"version":v,"method":m,"group_status":group_status,"n_middle":center,
                    "n_boundary":boundary,"n_unclassified_finite":unclassified,"model_source":loc(source)}
    fields = ["n_original_finite","n_original_S","n_original_R","n_complete_S","n_complete_R",
              "n_support_S","n_support_R","D_low","D_high","design_rank","design_columns",
              "scaled_kappa","G_residual_fraction","effect","plan_id"]
    if model is None:
        return base|dict.fromkeys(fields,np.nan)|{"status":"ARCHIVE_M1_NOT_FIT",
            "reason":"Archived reduced cycle M1 was not run for this historical study"}
    effect = model.effect
    reason = model.get("not_estimable_reason",model.reason)
    if not np.isfinite(effect) and (pd.isna(reason) or not reason):
        reason = str(model.status)
    return base|{k:model[k] for k in fields}|{"status":"ESTIMABLE" if np.isfinite(effect) else "HOLD",
                                             "reason":None if np.isfinite(effect) else reason}


def summaries(u,ov):
    donor_columns = ["dataset_id","donor_id","signature_id","version"]
    expected = u.drop_duplicates("signature_id").set_index("signature_id").expected_direction.to_dict()
    donors = []
    for key,f in u.groupby(donor_columns,sort=True):
        g = f.pivot(index="unit_id",columns="method",values="effect")
        required = g.notna().all(axis=1)
        shared = sorted(g.index[required])
        dims = dict(zip(donor_columns,key))
        just = ov[ov.dataset_id.eq(key[0]) & ov.donor_id.eq(key[1]) & ov.signature_id.eq(key[2])]
        groupable = just[just.both_groupable]
        for m in METHODS:
            a = f[f.method.eq(m)].set_index("unit_id",verify_integrity=True)
            ok = a.effect.notna()
            own = a.loc[ok]
            both = a.loc[shared]
            o = {"method":m,"expected_direction":expected[key[2]],"n_units_registered":len(a),
                 "n_units_estimable":len(own),"n_units_same_both_methods":len(both),
                 "n_units_membership":len(groupable),"n_units_membership_on_same_both_methods":int(
                     groupable.unit_id.isin(shared).sum()),
                 "own_unit_ids":"|".join(sorted(own.index)),"shared_unit_ids":"|".join(shared),
                 "HOLD_reasons":" | ".join(f"{ix} {v}" for ix,v in a.loc[~ok,"reason"].items()),
                 "own_effect":own.effect.mean(),"same_units_effect":both.effect.mean(),
                 "both_finite_on_groupable_units":groupable.both_finite.sum(min_count=1),
                 "registered_n":a.registered_n.sum(min_count=1)}
            for side in ("S","R"):
                o[side+"_intersection_sum"] = groupable[side+"_intersection"].sum(min_count=1)
                o[side+"_union_sum"] = groupable[side+"_union"].sum(min_count=1)
                o[side+"_Jaccard_equal_unit"] = groupable[side+"_jaccard"].mean()
                o[side+"_Jaccard_on_same_estimable_unit"] = groupable.loc[
                    groupable.unit_id.isin(shared),side+"_jaccard"].mean()
                o["own_n_"+side] = own["n_support_"+side].sum(min_count=1)
                o["shared_n_"+side] = both["n_support_"+side].sum(min_count=1)
            donors.append(dims|o)
    d = pd.DataFrame(donors)
    assert len(d)==504 and not d.duplicated(donor_columns+["method"]).any()
    d["absolute_effect"] = d.own_effect.abs()
    d["direction"] = np.select([d.own_effect.isna(),d.own_effect.eq(0),
                              np.sign(d.own_effect).eq(d.expected_direction)],["HOLD","zero","same"],default="opposite")
    d["near_zero_flag"] = d.own_effect.notna()&d.own_effect.abs().lt(.01)
    shared = d.pivot(index=donor_columns,columns="method",values="same_units_effect")
    gap = shared[METHODS[1]]-shared[METHODS[0]]
    d = d.merge(gap.rename("bcs_minus_ucell_on_same_units").reset_index(),
                on=donor_columns,validate="many_to_one")
    d["absolute_method_difference_on_same_units"] = d.bcs_minus_ucell_on_same_units.abs()
    a = d.pivot(index=["dataset_id","donor_id","signature_id","method"],columns="version",values="own_effect")
    flipped = a.notna().all(axis=1)&(np.sign(a[VERSION])*np.sign(a[REDUCED])<0)
    d = d.merge(flipped.rename("signed_version_flip").reset_index(),
                on=["dataset_id","donor_id","signature_id","method"],validate="many_to_one")
    studies = []
    for key,r in d.groupby(["dataset_id","signature_id","version","method"],sort=True):
        good = r[r.own_effect.notna()]
        f = good.own_effect
        studies.append(dict(zip(["dataset_id","signature_id","version","method"],key))|{
            "n_registered_donors":len(r),"n_estimable_donors":len(good),
            "n_missing":len(r)-len(good),"n_same":int(good.direction.eq("same").sum()),
            "n_opposite":int(good.direction.eq("opposite").sum()),"n_zero":int(good.direction.eq("zero").sum()),
            "n_near_zero_nonzero":int((good.near_zero_flag&f.ne(0)).sum()),
            "n_estimated_units":int(good.n_units_estimable.sum()),
            "n_donors_same_units_both_methods":int(r.same_units_effect.notna().sum()),
            "effect_mean":f.mean(),"effect_median":f.median(),"effect_min":f.min(),"effect_max":f.max(),
            "n_donors_with_membership":int(r.n_units_membership.gt(0).sum()),
            "S_Jaccard_donor_median":r.S_Jaccard_equal_unit.median(),
            "R_Jaccard_donor_median":r.R_Jaccard_equal_unit.median(),
            "n_version_flips":int(r.signed_version_flip.sum())})
    return d,pd.DataFrame(studies)


def main():
    plan = frozen()
    u,ov,sources = exact_units(plan)
    d,s = summaries(u,ov)
    for col,j in (("study_display_short",0),("study_model",1),("measurement",2)):
        labels = {k:v[j] for k,v in STUDY_DISPLAY.items()}
        d[col] = d.dataset_id.map(labels)
    for key,col in (("drug","drug"),("source","signature_source")):
        d[col] = d.signature_id.map({k:v[key] for k,v in plan["signatures"].items()})
    prev = read(HIST_DON).set_index(["dataset_id","donor_id","signature_id"],verify_integrity=True)
    checks = []
    for a in d[d.dataset_id.isin(STUDIES[:4]) & d.version.eq(VERSION)].itertuples():
        origin = prev.loc[a.dataset_id,a.donor_id,a.signature_id]
        old = origin[a.method+"_effect_own_units"]
        both = origin[a.method+"_effect_paired_units"]
        delta = abs(old-a.own_effect)
        diff = abs(both-a.same_units_effect)
        assert (pd.isna(old) and pd.isna(a.own_effect)) or delta<1e-12
        assert (pd.isna(both) and pd.isna(a.same_units_effect)) or diff<1e-12
        checks.append({"dataset_id":a.dataset_id,"donor_id":a.donor_id,"signature_id":a.signature_id,
                       "method":a.method,"own_abs_difference":delta,"paired_abs_difference":diff})
    write(TABLE/"r3_unit_evidence.csv",u)
    write(TABLE/"r3_unit_membership.csv",ov)
    write(TABLE/"r3_donor_total.csv",d)
    write(TABLE/"r3_near_zero_and_version_flip.csv",d[d.near_zero_flag|d.signed_version_flip])
    write(TABLE/"r3_study_summary.csv",s)
    write(CHECK/"archived_donor_effect_reconciliation.csv",checks)
    save(CHECK/"r3_comparison_receipt.json",{"status":"PASS","time_beijing":now(),
        "inputs":attestation(sources),"planned_unit_model_rows":len(u),"planned_donor_method_rows":len(d),
        "no_label_recut":True,"old_main_effects_reconciled":len(checks),"membership_ratios_reconciled":True})
    print(s[s.dataset_id.eq(CRC)].to_string(index=False))


if __name__=="__main__":
    main()
