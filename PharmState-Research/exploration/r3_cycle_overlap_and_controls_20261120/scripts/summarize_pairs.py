"""Aggregate paired cycle effects on the same eligible units within each donor."""
from common import *

RAW = TABLE/"unit_model_pairs.csv"
UNITS = TABLE/"r3_cycle_unit_pairs.csv"
DONORS = TABLE/"r3_cycle_donor_pairs.csv"
SUMMARY = TABLE/"r3_cycle_study_summary.csv"
LOO = TABLE/"r3_cycle_leave_one_donor.csv"
FLAGGED = TABLE/"r3_cycle_near_zero_and_flips.csv"


def direction(x,expected):
    return np.select([x.isna(),x.eq(0),np.sign(x).eq(expected)],
                     ["HOLD","zero","expected"],default="opposite")


def add_changes(f,full,reduced):
    f["difference_164_minus_312"] = f[reduced]-f[full]
    f["absolute_difference"] = f.difference_164_minus_312.abs()
    f["absolute_magnitude_312"] = f[full].abs()
    f["absolute_magnitude_164"] = f[reduced].abs()
    f["magnitude_drop"] = f[full].abs()-f[reduced].abs()
    f["direction_312"] = direction(f[full],f.expected)
    f["direction_164"] = direction(f[reduced],f.expected)
    f["near_zero_312_nonzero"] = f[full].notna()&f[full].abs().lt(.01)&f[full].ne(0)
    f["near_zero_164_nonzero"] = f[reduced].notna()&f[reduced].abs().lt(.01)&f[reduced].ne(0)
    f["version_flip"] = f[full]*f[reduced]<0
    return f


def summarize_donors(units):
    rows = []
    for key,g in units.groupby(DKEY,sort=True):
        p = g[g.pair_status.eq("PAIRED")]
        a = g[g.full_effect.notna()]
        b = g[g.reduced_effect.notna()]
        why = " | ".join(f"{u.unit_id} {u.pair_reason}" for u in g[g.pair_status.ne("PAIRED")].itertuples())
        k = dict(zip(DKEY,key))
        label,study,measure = STUDY_DISPLAY[k["dataset_id"]]
        rows.append(k|{"study_display":label,"study_model":study,"measurement":measure,
                       "expected":int(g.expected.iloc[0]),"n_units_registered":len(g),"n_units_312":len(a),
                       "n_units_164":len(b),"n_units_paired":len(p),
                       "n_input_cells_or_nuclei":int(g.n_registered.sum()),
                       "units_312":"|".join(sorted(a.unit_id)),"units_164":"|".join(sorted(b.unit_id)),
                       "paired_units":"|".join(sorted(p.unit_id)),"hold_reasons":why,
                       "effect_312_own":a.full_effect.mean(),"effect_164_own":b.reduced_effect.mean(),
                       "effect_312_paired":p.paired_full.mean(),"effect_164_paired":p.paired_reduced.mean(),
                       "paired_S":p.paired_S.sum(min_count=1),"paired_R":p.paired_R.sum(min_count=1),
                       "paired_status":"PAIRED" if len(p) else "HOLD",
                       "n_units_intersection_refit":int(p.support_relation.eq("intersection_refit").sum())})
    f = add_changes(pd.DataFrame(rows),"effect_312_paired","effect_164_paired")
    assert len(f)==252 and not f.duplicated(DKEY).any()
    return f


def reconcile_accepted(donors):
    f = read(ARCHIVE_DONORS)
    report = []
    for v,col in ((VERSION,"effect_312_own"),(REDUCED,"effect_164_own")):
        prior = f[f.version.eq(v)]
        if v==REDUCED:
            prior = prior[~prior.dataset_id.isin(REPLAY)]
        chk = prior[DKEY+["own_effect","n_units_estimable","own_n_S","own_n_R"]].merge(
            donors,on=DKEY,validate="one_to_one")
        np.testing.assert_allclose(chk[col],chk.own_effect,atol=1e-12,rtol=0)
        np.testing.assert_array_equal(chk["n_units_312" if v==VERSION else "n_units_164"],chk.n_units_estimable)
        # A difference in paired units would not invalidate the own-support replay.
        p = chk[(chk.n_units_paired==chk.n_units_estimable)&chk.n_units_paired.gt(0)&
                chk.n_units_intersection_refit.eq(0)]
        np.testing.assert_array_equal(p[["own_n_S","own_n_R"]],p[["paired_S","paired_R"]])
        report.append({"version":v,"donor_positions_checked":len(chk),"stored_effects_reconciled":int(chk[col].count()),
                       "max_abs_difference":float((chk.own_effect-chk[col]).abs().max()),
                       "paired_denominators_reconciled":len(p)})
    return report


def summarize_studies(d,loo_min):
    rows,leave_out = [],[]
    for key,g in d.groupby(SKEY,sort=True):
        f = g[g.paired_status.eq("PAIRED")]
        info = dict(zip(SKEY,key))
        expected = int(g.expected.iloc[0])
        r = info|{"expected":expected,"registered":len(g),"estimable_312_own":int(g.effect_312_own.count()),
                  "estimable_164_own":int(g.effect_164_own.count()),"paired":len(f),"HOLD":len(g)-len(f),
                  "n_units_paired":int(f.n_units_paired.sum()),
                  "mean_312_own":g.effect_312_own.mean(),"mean_164_own":g.effect_164_own.mean(),
                  "mean_312_paired":f.effect_312_paired.mean(),"mean_164_paired":f.effect_164_paired.mean(),
                  "mean_change":f.difference_164_minus_312.mean(),
                  "mean_abs_donor_change":f.absolute_difference.mean(),
                  "median_abs_donor_change":f.absolute_difference.median(),
                  "mean_donor_magnitude_drop":f.magnitude_drop.mean(),
                  "same_sign_both_expected":int((f.direction_312.eq("expected")&f.direction_164.eq("expected")).sum()),
                  "sign_flips":int(f.version_flip.sum()),
                  "min_312":f.effect_312_paired.min(),"max_312":f.effect_312_paired.max(),
                  "min_164":f.effect_164_paired.min(),"max_164":f.effect_164_paired.max(),
                  "paired_S_total":f.paired_S.sum(min_count=1),"paired_R_total":f.paired_R.sum(min_count=1)}
        r["absolute_study_mean_change"] = abs(r["mean_change"])
        for v in (312,164):
            r[f"expected_{v}"] = int(f[f"direction_{v}"].eq("expected").sum())
            r[f"opposite_{v}"] = int(f[f"direction_{v}"].eq("opposite").sum())
            r[f"zero_{v}"] = int(f[f"direction_{v}"].eq("zero").sum())
            r[f"near_zero_{v}"] = int(f[f"near_zero_{v}_nonzero"].sum())
        x = []
        if len(f)>=loo_min:
            for j in f.index:
                p = f.drop(j)
                rec = info|{"omitted_donor":f.loc[j,"donor_id"],"remaining_donors":len(p),
                            "mean_312":p.effect_312_paired.mean(),"mean_164":p.effect_164_paired.mean(),
                            "mean_164_minus_312":p.difference_164_minus_312.mean()}
                x.append(rec)
            leave_out.extend(x)
        r["loo_status"] = "DESCRIPTIVE" if x else "fewer_than_"+str(loo_min)+"_paired_donors"
        for field in ("mean_312","mean_164","mean_164_minus_312"):
            vals = [z[field] for z in x]
            r[f"loo_{field}_min"] = min(vals) if len(vals) else None
            r[f"loo_{field}_max"] = max(vals) if len(vals) else None
        rows.append(r)
    s = pd.DataFrame(rows)
    assert len(s)==36 and len(s[s.paired.eq(0)])>=2
    return s,pd.DataFrame(leave_out)


def main():
    cfg = frozen()
    done = load(CHECK/"old_312_replay.json")
    assert done["status"]=="PASS"
    u = read(RAW)
    assert len(u)==498 and not u.duplicated(KEY).any()
    assert u.paired_full.notna().eq(u.paired_reduced.notna()).all()
    assert u.paired_full.notna().eq(u.pair_status.eq("PAIRED")).all()
    for p in ("full","reduced"):
        assert u.loc[u[f"{p}_effect"].isna(),f"{p}_reason"].notna().all()
    u = add_changes(u,"paired_full","paired_reduced")
    d = summarize_donors(u)
    val = reconcile_accepted(d)
    s,loo = summarize_studies(d,cfg["paired"]["loo_min_donors"])
    for x in (u,d,s,loo):
        x["drug"] = x.signature_id.map({key:v["drug"] for key,v in cfg["signatures"].items()})
        x["signature_source"] = x.signature_id.map({key:v["source"] for key,v in cfg["signatures"].items()})
    write(UNITS,u)
    write(DONORS,d)
    write(SUMMARY,s)
    write(LOO,loo)
    write(FLAGGED,d[d.version_flip|d.near_zero_312_nonzero|d.near_zero_164_nonzero])
    save(CHECK/"six_study_pairing.json",{"status":"PASS","verified_beijing":now(),"unit_planned":len(u),
        "unit_paired":int(u.pair_status.eq("PAIRED").sum()),"support_relationships":u.support_relation.value_counts().to_dict(),
        "donor_planned":len(d),"donor_paired":int(d.paired_status.eq("PAIRED").sum()),
        "original_donor_reconciliation":val,"new_164_positions":len(u[u.dataset_id.isin(REPLAY)]),
        "new_164_estimable":int(u.loc[u.dataset_id.isin(REPLAY),"reduced_effect"].count()),
        "input":attestation([RAW,ARCHIVE_DONORS]),"output":attestation([UNITS,DONORS,SUMMARY,LOO,FLAGGED])})
    event("six_study_pairing","complete","Original 312 replay prerequisite met, historical 164 fits and six-study paired summaries verified",("statistical-analysis",))
    print("SIX_STUDY_PAIRED",int(d.paired_status.eq("PAIRED").sum()),"/",len(d),
          "FLIPS",int(d.version_flip.sum()))


if __name__=="__main__":
    main()
