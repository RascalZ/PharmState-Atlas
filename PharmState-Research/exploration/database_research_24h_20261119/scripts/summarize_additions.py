from common import *

def assert_prior_gates():
    p=read(TABLE/"prior_0_of_24.csv")
    q=read(TABLE/"prior_0_of_9.csv")
    assert len(p)==24 and len(q)==9
    assert p.classification.str.contains("not_qualified|HOLD|no_result|insufficient|not_comparable",regex=True).all(),p.classification.unique()
    assert q.classification.str.contains("not_qualified|HOLD|no_result|insufficient|not_comparable",regex=True).all(),q.classification.unique()
    write("preserved_validation_gates.csv",[
        {"gate":"first_round_cross_study","qualified":0,"planned":24,"file":"tables/prior_0_of_24.csv"},
        {"gate":"noncycle_refinement","qualified":0,"planned":9,"file":"tables/prior_0_of_9.csv"},
    ])

def labelled_r4():
    p=read(TABLE/"known_state_composition_and_events.csv")
    q=read(TABLE/"known_state_within_state_support.csv")
    kk=["dataset_id","donor_id","unit_id","method","signature_id","signature_source","program_version","author_state"]
    a=p[p.arm.eq("S")].drop(columns="arm")
    b=p[p.arm.eq("R")].drop(columns="arm")
    pairs=a.merge(b,on=kk,validate="one_to_one",suffixes=("_S","_R"))
    pairs=pairs.merge(q.rename(columns={"state":"author_state"})[
        kk+["support_status","reason","overlap_n_S","overlap_n_R","overlap_events_S","overlap_events_R","within_matched_depth_cycle_pp"]],
        on=kk,how="left",validate="one_to_one")
    pairs["observed_within_state_pp"]=100*(pairs.fraction_colow_in_state_S-pairs.fraction_colow_in_state_R)
    pairs["state_pct_diff_on_all_supported"]=100*(pairs.state_fraction_of_all_arm_S-pairs.state_fraction_of_all_arm_R)
    pairs["state_pct_diff_among_matched"]=100*(pairs.state_fraction_of_matched_arm_S-pairs.state_fraction_of_matched_arm_R)
    assert len(pairs)==48
    for key,a in pairs.groupby(kk[:-1]):
        for g in ["S","R"]:
            assert a[f"n_cells_{g}"].sum()==a[f"n_original_support_{g}"].iloc[0]
            assert a[f"n_colow_{g}"].sum()==a[f"n_original_colow_{g}"].iloc[0]
            assert abs(a[f"state_fraction_of_all_arm_{g}"].sum()-1)<1e-12
    write("known_state_paired_descriptives.csv",pairs)
    sy=[]
    for (ds,m,s),p in pairs.groupby(["dataset_id","method","author_state"],sort=False):
        z=p[p.support_status.eq("COMPARABLE")]
        sy.append({"dataset_id":ds,"method":m,"author_state":s,"registered_donors":len(p),
                   "n_donors_both_arms_nonempty":int(((p.n_cells_S>0)&(p.n_cells_R>0)).sum()),
                   "mean_state_pct_diff_among_matched":p.state_pct_diff_among_matched.mean(),
                   "mean_coverage_unadjusted_within_state_pp":p.observed_within_state_pp.mean(),
                   "mean_S_rate_when_both_arms_nonempty":p.loc[p.observed_within_state_pp.notna(),"fraction_colow_in_state_S"].mean(),
                   "mean_R_rate_when_both_arms_nonempty":p.loc[p.observed_within_state_pp.notna(),"fraction_colow_in_state_R"].mean(),
                   "comparable_state_effect_definition":"raw S-R joint-low in depth/cycle overlap in this state",
                   **signs(z.within_matched_depth_cycle_pp)})
    write("known_state_descriptive_summary.csv",sy)

def independent_r3():
    e=read(TABLE/"independent_cycle_effects.csv")
    q=read(TABLE/"independent_unit_qualification.csv")
    assert e.dataset_id.unique().tolist()==["GSE214295"]
    sumr=[]
    for (s,m,v),p in e.groupby(["signature_id","method","version"]):
        dr=p.set_index("donor_id")
        assert dr.index.is_unique
        sumr.append({"dataset_id":"GSE214295","signature_id":s,"drug":SIG[s][0],"signature_source":SIG[s][1],
                     "version":v,"method":m,"registered_donors":len(p),"n_expected":p.matches_prior_direction.eq(True).sum(),
                     **signs(p.effect)})
    write("independent_cycle_summary.csv",sumr)
    pair=[]
    for a in q.itertuples():
        if a.status!="PASS":
            continue
        p=TASK/a.case_file
        assert sha(p)==a.sha256
        d=read(p,float_precision="round_trip")
        for s,(drug,src,ex) in SIG.items():
            z=[d[s+"__"+m+"__score"] for m in METHODS]
            both=np.isfinite(z[0])&np.isfinite(z[1])
            record={"dataset_id":"GSE214295","donor_id":a.donor_id,"unit_id":a.unit_id,"gsm":a.gsm,
                    "drug":drug,"signature_id":s,"signature_source":src,"expected_direction":ex,"version":VERSION,
                    "program":"cycle_program","effect_definition":"M1 depth-adjusted","registered_cells":len(d),
                    "shared_finite_across_groupable_units":int(both.sum()),"n_units_planned":1,
                    "paired_effect_unit_ids":a.unit_id,"effect_source":"tables/independent_cycle_effects.csv"}
            c=e[e.donor_id.eq(a.donor_id)&e.version.eq(VERSION)&e.signature_id.eq(s)].set_index("method")
            assert len(c)==2
            record["n_units_with_both_effects"]=int(c.effect.notna().all())
            for m in METHODS:
                record[m+"_effect_own_units"]=c.loc[m,"effect"]
                record[m+"_effect_paired_units"]=c.loc[m,"effect"] if record["n_units_with_both_effects"] else np.nan
                record[m+"_effect_support_S_own_units"]=c.loc[m,"n_support_S"]
                record[m+"_effect_support_R_own_units"]=c.loc[m,"n_support_R"]
                record[m+"_hold_reasons"]=c.loc[m,"not_estimable_reason"]
            for g in ["S","R"]:
                h=[d[s+"__"+m+"__label"].eq("pred_"+g)&both for m in METHODS]
                un=int((h[0]|h[1]).sum())
                n=int((h[0]&h[1]).sum())
                record[g+"_intersection"]=n
                record[g+"_union"]=un
                record[g+"_Jaccard_equal_unit"]=(n/un if un else np.nan)
                record[g+"_Jaccard_paired_effect_units"]=record[g+"_Jaccard_equal_unit"] if record["n_units_with_both_effects"] else np.nan
            vals=c.effect.to_numpy()
            record["paired_direction"]="HOLD" if np.isnan(vals).any() else "both_positive" if min(vals)>0 else "both_negative" if max(vals)<0 else "different_or_zero"
            pair.append(record)
    write("independent_donor_pairs.csv",pair)
    sources=Sources()
    axis=IND/"units/GSE297148_HCM_CSHL_0073_C25/author_var.csv.gz"
    src=sources.add(axis,"existing HCMI GRCh38 symbol and stable gene ID reference")
    z=read(axis,index_col=0)
    ids=z.loc[z.index=="GPX1","gene_ids"].dropna().unique().tolist()
    assert len(ids)==1
    row=[]
    for a in q.itertuples():
        f=TASK/"inputs/independent_214295"/a.unit_id/"feature_mapping.csv.gz"
        if not f.exists():
            continue
        loc=sources.add(f,"third-study native symbol/ID crosscheck")
        pg=read(f)
        row.append({"unit_id":a.unit_id,"symbol":"GPX1","author_HCMI_gene_id":ids[0],
                    "n_symbol_in_GSE214295":int(pg.symbol.eq("GPX1").sum()),
                    "n_exact_stable_id_in_GSE214295":int(pg.gene_id.astype(str).str.split(".").str[0].eq(ids[0]).sum()),
                    "source_comparison_axis":src,"source_third_axis":loc})
    write("independent_missing_GPX1_trace.csv",row)
    sources.save("third_study_gpx1_trace_hashes.csv")

assert_prior_gates()
labelled_r4()
independent_r3()
print("SUPPLEMENTARY_DATA_SUMMARIES_COMPLETE")
