"""Verify manuscript denominators and durable delivery artifacts."""
from collections import Counter
import re
import sqlite3

from context import *
from write_results import stage_results,membership_results,cycle_results,colow_results

PAPER_DIR = TASK/"manuscript"
DB = TASK/"database/ODRP_crc_author_review.sqlite"


def confirm_nuclei(qualification,models,units):
    ret = load(CHECK/"crc_scoring_receipts.json")
    info = read(INPUT/"crc_scored_units.csv")
    group = read(TABLE/"crc_scoring_groups.csv")
    source = units.set_index(["unit_id","signature_id"],verify_integrity=True)
    signatures = load(CONFIG)["signatures"]
    out = Counter()
    for row in ret["units"]:
        if row["status"]!="PASS":
            assert not models.loc[models.unit_id.eq(row["unit_id"]),"effect"].notna().any()
            out["unit_scoring_HOLD"] += 1
            continue
        f = TASK/row["case_file"]
        assert sha(f)==row["case_sha256"]
        nucs = read(f)
        q = qualification[qualification.unit_id.eq(row["unit_id"])].iloc[0]
        assert int(q.nuclei_positive_RNA)==len(nucs) and nucs.cell_id.is_unique
        assert int(q.total_GEX_UMI)==int(nucs.n_counts.sum())
        np.testing.assert_allclose(nucs.D,np.log1p(nucs.n_counts),atol=1e-12,rtol=0)
        depth_file = PROJECT/q.nucleus_rna_depth_source
        assert sha(depth_file)==q.nucleus_rna_depth_sha256
        native = read(depth_file)
        native = native[native.RNA_UMI.gt(0)].reset_index(drop=True)
        tags = native.library_namespace+"::"+native.barcode
        assert nucs.cell_id.eq(tags).all()
        assert nucs.n_counts.eq(native.RNA_UMI).all() and nucs.n_genes.eq(native.n_detected_RNA_genes).all()
        out["native_RNA_axes_and_depths_verified"] += len(native)
        out["unit_scoring_PASS"] += 1
        for sid in signatures:
            prefix = [sid+"__"+m for m in METHODS]
            both = np.isfinite(nucs[[x+"__score" for x in prefix]]).all(axis=1)
            old = source.loc[row["unit_id"],sid]
            assert int(both.sum())==old.both_finite
            for arm in ("S","R"):
                a,b = [nucs[x+"__label"].eq("pred_"+arm)&both for x in prefix]
                assert int((a&b).sum())==old[arm+"_intersection"] and int((a|b).sum())==old[arm+"_union"]
                out["membership_set_checks"] += 1
            for m,x in zip(METHODS,prefix):
                lab = nucs[x+"__label"]
                result = group[group.unit_id.eq(row["unit_id"])&group.signature_id.eq(sid)&group.method.eq(m)]
                assert len(result)==1
                s = result.iloc[0]
                for code,name in (("pred_S","n_S"),("pred_R","n_R"),("middle","n_middle"),
                                  ("boundary_tie","n_boundary"),("unclassifiable","n_unclassified_finite"),
                                  ("not_scored","n_not_scored")):
                    assert int(lab.eq(code).sum())==s[name],(row["unit_id"],sid,m,code)
                assert int(np.isfinite(nucs[x+"__score"]).sum())==s.n_finite
                scoped = models[models.unit_id.eq(row["unit_id"])&models.signature_id.eq(sid)&models.method.eq(m)]
                for fit in scoped[scoped.effect.notna()].itertuples():
                    assert fit.n_support_S>=100 and fit.n_support_R>=100
                    assert fit.n_support_S<=fit.n_original_S and fit.n_support_R<=fit.n_original_R
                    assert fit.design_rank==fit.design_columns==5 and fit.scaled_kappa<=1e8
                    assert fit.G_residual_fraction>=.05
                out["original_label_denominator_checks"] += 1
    assert out["unit_scoring_PASS"]+out["unit_scoring_HOLD"]==len(info)==9
    return dict(out)


def confirm_figure1(donors,summary,studies):
    src = read(TABLE/"figure1_source.csv")
    counts = read(CHECK/"fig1_panel_counts.csv")
    for r in counts.itertuples():
        d = src[src.figure_inclusion&src.dataset_id.eq(r.dataset_id)&src.signature_id.eq(r.signature_id)]
        s = summary[summary.version.eq(VERSION)&summary.dataset_id.eq(r.dataset_id)&
                    summary.signature_id.eq(r.signature_id)]
        if r.measure in METHODS:
            a = d[d.method.eq(r.measure)]
            b = s[s.method.eq(r.measure)].iloc[0]
            assert len(a)==r.registered==b.n_registered_donors
            assert a.own_effect.notna().sum()==r.points==b.n_estimable_donors
        else:
            a = d[d.method.eq(METHODS[0])]
            b = s.iloc[0]
            assert len(a)==r.registered==b.n_registered_donors
            assert a[r.measure].notna().sum()==r.points==b.n_donors_with_membership
    original = donors[donors.version.eq(VERSION)].set_index(["dataset_id","donor_id","signature_id","method"])
    source = src.set_index(original.index.names)
    pd.testing.assert_series_equal(source.own_effect,original.own_effect)
    labels = studies.set_index("dataset_id").display_short
    assert src.study_display_short.eq(src.dataset_id.map(labels)).all()
    return len(counts)


def confirm_figure2():
    for f in load(CHECK/"figure2_unchanged_receipt.json"):
        assert sha(PROJECT/f["file"])==sha(PROJECT/f["archive"])==f["sha256"]
    tab = read(TABLE/"figure2_actual_rates_source.csv")
    assert len(tab)==32 and tab.apoptosis_genes.eq(159).all()
    archived = read(BASE/"tables/colow_studies.csv")
    for key,x in tab.groupby(["dataset_id","method"]):
        x = x[x.status.eq("ESTIMABLE_ACTUAL")]
        good = archived[archived.dataset_id.eq(key[0])&archived.method.eq(key[1])&
                        archived.version.eq("fixed_full")].iloc[0]
        assert len(x)==good.estimable_donors and x.difference_pp.gt(0).sum()==good.positive
        for side in ("S","R"):
            pr = x["events_"+side]/x["n_"+side]
            np.testing.assert_allclose(pr,x[side+"_fraction"],atol=1e-12,rtol=0)
            assert abs(pr.mean()*100-good["mean_"+side+"_pct"])<1e-10
    return len(tab)


def confirm_writing(studies,qual,summary,donors,trace):
    report = PAPER_DIR/"Results.md"
    groups = stage_results(studies,qual)+membership_results(summary,trace)+cycle_results(summary,donors)+colow_results()
    results = report.read_text(encoding="utf-8")
    assert results=="\n\n".join(["# Results",*groups])+"\n"
    docs = [TASK/"README.md",TASK/"GSE294559_来源与资格.md",TASK/"结果与文章安排.md",TASK/"queries/README.md",
            PAPER_DIR/"Methods.md",PAPER_DIR/"Discussion.md",PAPER_DIR/"图注.md",PAPER_DIR/"补充结果.md",report]
    mix = studies.set_index("dataset_id").loc["GSE214295","model"]
    assert mix in results and mix in (PAPER_DIR/"图注.md").read_text(encoding="utf-8")
    links = 0
    for f in docs:
        for d in re.findall(r"\]\(([^)]+)\)",f.read_text(encoding="utf-8")):
            if d.startswith(("http://","https://","#")):
                continue
            p, _, _ = d.partition("#")
            target = (f.parent/p).resolve()
            if target!=(CHECK/"final_qa.json").resolve():
                assert target.exists(),(f.name,d)
            links += 1
    return docs,links


def main():
    frozen()
    check_attestation(load(CHECK/"crc_eligibility.json")["source_files"])
    artists = load(CHECK/"main_figure_receipt.json")
    check_attestation(artists["inputs"])
    check_attestation(artists["outputs"])
    tables = ["crc_input_qualification","study_qualification","crc_unit_effects","r3_unit_membership",
              "r3_donor_total","r3_study_summary"]
    qual,studies,models,unit_membership,donors,study_summary = [read(TABLE/(t+".csv")) for t in tables]
    assert len(qual)==9 and len(models)==108 and len(donors)==504 and len(unit_membership)==249
    assert qual.donor_id.is_unique and qual.gsm_GEX.is_unique
    assert models.plan_id.is_unique and models.loc[models.effect.isna(),"reason"].notna().all()
    flagged = TABLE/"r3_near_zero_and_version_flip.csv"
    pd.testing.assert_frame_equal(read(flagged),donors[donors.near_zero_flag|donors.signed_version_flip].reset_index(drop=True),
                                  check_dtype=False)
    confirmed = confirm_nuclei(qual,models,unit_membership[unit_membership.dataset_id.eq(CRC)])
    plot1 = confirm_figure1(donors,study_summary,studies)
    plot2 = confirm_figure2()
    data = load(CHECK/"database_qa.json")
    assert data["status"]=="PASS" and data["database_sha256"]==sha(DB)
    assert list(data["query_rows"].values())==[16,16,72,88,93,166]
    trace = load(CHECK/"reader_query_to_denominators.json")
    save(CHECK/"software_runtime.json",{"python":sys.version.split()[0],"numpy":np.__version__,
          "pandas":pd.__version__,"sqlite":sqlite3.sqlite_version,
          "h5py":load(CHECK/"crc_eligibility.json")["h5py"],
          "rna_scoring_adapters":[row.get("R_readback") for row in load(CHECK/"crc_scoring_receipts.json")["units"]]})
    docs,links = confirm_writing(studies,qual,study_summary,donors,trace)
    scripts = list((TASK/"scripts").glob("*.py"))+list((TASK/"scripts").glob("*.R"))+[TASK/"run.ps1"]
    outcomes = [TABLE/(t+".csv") for t in tables]+[flagged]
    queries = list((TASK/"queries").glob("*.sql"))+list((TASK/"queries").glob("*.csv"))
    results = {"status":"PASS","checked_at":now(),"input_slots":len(qual),
               "input_PASS":int(qual.eligibility.eq("PASS").sum()),
               "input_PARTIAL":int(qual.eligibility.eq("PARTIAL").sum()),
               "crc_m1_planned":len(models),"crc_m1_estimable":int(models.effect.notna().sum()),
               "archive_main_donor_effect_pairs":load(CHECK/"r3_comparison_receipt.json")["old_main_effects_reconciled"],
               "donor_rows":len(donors),"unit_memberships":len(unit_membership),
               "scored_nucleus_checks":confirmed,"figure1_denominator_checks":plot1,
               "figure2_159_donor_method_rows":plot2,"reader_query_rows":data["query_rows"],
               "reader_trace":trace,"markdown_local_links":links,
               "historical_table_intact":data["history_study_table_unmodified"],
               "scientific_gate":load(CHECK/"freeze.json")["method_gate"],"author_signoff":"pending",
               "manifest":attestation(scripts+docs+outcomes+queries+[DB])}
    save(CHECK/"final_qa.json",results)
    event("delivery_audit","complete","New donor and overlap denominators, author draft, figures, historical query results and reader trace checked",
          ("statistical-analysis","scientific-visualization","scientific-writing"))
    print("DELIVERY_QA_PASS",results["crc_m1_estimable"],"/",results["crc_m1_planned"],data["query_rows"])


if __name__=="__main__":
    main()
