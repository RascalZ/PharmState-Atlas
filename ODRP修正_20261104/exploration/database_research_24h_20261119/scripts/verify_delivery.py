from common import *
import argparse
import sqlite3
from importlib.metadata import version
from datetime import timedelta

p=argparse.ArgumentParser()
p.add_argument("--phase",choices=["before_database","final"],required=True)
args=p.parse_args()
tests={}
def check(name,condition):
    tests[name]=bool(condition)
    if not condition:
        raise AssertionError(name)

# Donor roll-ups must reproduce the previous methods' own-support effects.
f=read(TABLE/"r3_donor_pairs.csv")
rr=read(REFINE/"tables/donor_effects.csv")
rr=rr[rr.cohort.eq("all")&rr.model.eq("M1")&rr.version.eq(VERSION)&rr.program.eq("cycle_program")]
nr=read(IVER/"供者级效应明细.csv")
nr=nr[nr.cohort.eq("all")&nr.model.eq("M1")&nr.version.eq(VERSION)&nr.program.eq("cycle_program")]
nr=nr.rename(columns={"donor_mean_effect":"effect"})
hh=pd.concat([rr,nr],ignore_index=True)
keys=["dataset_id","donor_id","signature_id"]
dr=[]
for m in METHODS:
    q=f[f.signature_id.isin(SIG)][keys+[m+"_effect_own_units"]]
    h=hh[hh.method.eq(m)][keys+["effect"]]
    assert not h.duplicated(keys).any()
    j=q.merge(h,on=keys,how="left",validate="one_to_one",indicator=True)
    j=j.rename(columns={m+"_effect_own_units":"reconstructed","effect":"archival"})
    j["method"]=m
    j["abs_lt_tolerance"]=(j.reconstructed.isna()&j.archival.isna())|j.reconstructed.sub(j.archival).abs().lt(1e-12)
    dr.append(j)
d=pd.concat(dr,ignore_index=True)
write("r3_own_unit_donor_reconciliation.csv",d,CHECK)
check("r3_original_donor_effects_within_1e-12",d.abs_lt_tolerance.all())
check("r3_original_rows",len(f)==148 and len(read(TABLE/"r3_unit_pairs.csv"))==324)

gb=read(TABLE/"new_gbm_support_steps.csv")
check("GSE185214_4_by_3_by_2",len(gb)==24 and gb.donor_id.nunique()==4)
check("GSE185214_erlotinib_0_per_method",gb.loc[gb.drug.eq("erlotinib"),"effect"].isna().all())
check("GSE185214_irinotecan_3_per_method",gb[gb.drug.eq("irinotecan")].groupby("method").effect.count().eq(3).all())
check("GSE185214_specific_donor_gate",gb[gb.donor_id.str.endswith("8539")].first_failed_step.eq("finite_scores_lt400").all())
r=read(TABLE/"known_state_match_by_arm.csv")
rr=r[r.dataset_id.eq(HCMI)]
ct=rr.n_one_to_one+rr.n_unmatched+rr.n_duplicate_nonunique+rr.n_conflict
check("state_support_totals_match",ct.eq(rr.n_original_support).all())
check("four_label_files_md5_verified",len(jread(CHECK/"hcmi_download.json")["files"])==4 and
      all(r["status"]=="PASS" for r in jread(CHECK/"hcmi_download.json")["files"]))
h=read(TABLE/"hcmi_state_library_receipts.csv")
check("state_nuclei_27961_matched",h.n_axis_one_to_one.sum()==27961 and h.n_input_axis.sum()==37829 and h.n_author_missing_from_axis.eq(0).all())
s=read(TABLE/"known_state_within_state_support.csv")
check("GLS_four_donors_each_method",len(s[s.support_status.eq("COMPARABLE")])==8 and s.loc[s.support_status.eq("COMPARABLE"),"state"].eq("GLS").all())
ms=read(TABLE/"known_state_donor_model_pairs.csv")
check("known_state_multiple_strata_hold",len(ms)==32 and ms.status.eq("HOLD").all())
ps=read(TABLE/"prior_p100_method_difference.csv").set_index("method")
check("preserve_p100_raw_and_model_disagreement",ps.loc["ucell_signed","standardized_difference"]<0<ps.loc["bcs","standardized_difference"]
      and ps.loc["ucell_signed","raw_S_minus_R"]<0<ps.loc["bcs","raw_S_minus_R"])
iv=read(TABLE/"independent_cycle_effects.csv")
colow=read(TABLE/"independent_colow_effects.csv")
check("independent_three_donors_separate",len(iv)==36 and iv.effect.notna().all() and iv.matches_prior_direction.eq(True).all())
check("independent_colow_HOLD_six",len(colow)==6 and colow.difference_pp.isna().all() and colow.reason.eq("fixed_full_program_gene_coverage_HOLD").all())
trace=read(TABLE/"independent_missing_GPX1_trace.csv")
check("GPX1_missing_by_both_symbol_and_stable_ID",len(trace)==3 and trace.n_symbol_in_GSE214295.eq(0).all() and trace.n_exact_stable_id_in_GSE214295.eq(0).all())
check("historical_candidate_denominators",len(read(TABLE/"prior_0_of_24.csv"))==24 and len(read(TABLE/"prior_0_of_9.csv"))==9)
release=REPAIR/"current_repair_release.json"
a=read(CHECK/"r3_input_hashes.csv").set_index("path")
check("release_sha_preserved",a.loc[diskpath(release),"sha256"]==sha(release))
if (CHECK/"matched_reference_complete.json").is_file():
    summary=read(TABLE/"matched_reference_summary.csv")
    ref=read(TABLE/"matched_donor_comparisons.csv")
    g=jread(CHECK/"matched_generation.json")
    replay=jread(CHECK/"matched_real_replay.json")
    check("matched_true_exact_raw_replay",replay["n_estimable"]==31 and replay["verified_u_and_bcs_scores_and_labels"]
          and replay["n_old_conditional_hold_with_valid_observed_rate"]==4 and replay["max_abs_gap_delta_pp"]<1e-10)
    check("match_99_design_pass",g["controls_accepted"]==99 and g["status"]=="PASS_BALANCE")
    check("all_3168_prespecified_ref_unit_method_rows",len(ref)==3168 and ref.control_id.nunique()==99)
    check("all_reference_outcomes_are_present_or_HOLD",ref.gap_pp_reference.notna().eq(ref.comparison_status_reference.eq("ESTIMABLE_ACTUAL")).all())
    check("ref_summary_4_separate_study_methods",len(summary)==4)
    # Independently reconstruct the paired statistic for the first and last fixed draw.
    h=read(TABLE/"matched_reference_draw_comparisons.csv")
    probes=[]
    for cid in ("ref_001","ref_099"):
        for (ds,m),z in ref[ref.control_id.eq(cid)].groupby(["dataset_id","method"]):
            p=z[z.paired].copy()
            a=h[h.dataset_id.eq(ds)&h.method.eq(m)&h.control_id.eq(cid)].iloc[0]
            correct=len(p)==a.paired_donors and abs(p.reference_minus_real_pp.mean()-a.reference_minus_real_pp)<1e-10
            probes.append({"control":cid,"dataset_id":ds,"method":m,"n_paired":len(p),"pass":correct})
    write("matched_draw_reconstruction_probe.csv",probes,CHECK)
    check("paired_statistic_probe",all(z["pass"] for z in probes))

if args.phase=="final":
    for k in ("01_new_GBM","02_GSE297148_two_versions","03_known_state_support"):
        check(k+"_saved", (TASK/"queries"/(k+".csv")).stat().st_size>200)
    a=jread(CHECK/"database_build_and_queries.json")
    check("database_read_only_checked",a["readonly_checked"] and a["integrity"]=="ok" and
          a["hash"]==sha(TASK/"database/ODRP_exploratory_results.sqlite"))
    w=TASK/"checks"/"clean_replay"
    p0=TASK/"figures/Fig1_R3_paired_donor_effects_and_membership.png"
    p1=w/"figure"/p0.name
    check("standalone_main_png_exact",p1.is_file() and sha(p0)==sha(p1))
    for f in (w/"query").glob("*.csv"):
        check("standalone_query_exact_"+f.stem,sha(f)==sha(TASK/"queries"/f.name))
    required=["结果与文章安排.md","README.md","图表来源与图注.md","复跑与核对.md"]
    for name in required:
        check("delivery_file_"+name,(TASK/name).stat().st_size>100)
    n=len(list((w/"query").glob("*.csv")))
    check("clean_query_executed",n>=1)
    files=[]
    for folder in ["tables","figures","queries","database","scripts"]:
        for f in sorted((TASK/folder).glob("*")):
            if f.is_file():
                files.append({"path":f.relative_to(TASK).as_posix(),"bytes":f.stat().st_size,"sha256":sha(f)})
    for n in required:
        f=TASK/n
        files.append({"path":n,"bytes":f.stat().st_size,"sha256":sha(f)})
    write("delivery_manifest.csv",files,CHECK)
jwrite(CHECK/(args.phase+"_qa.json"),{
    "utc":now(),"phase":args.phase,"technical_status":"PASS","checks":tests,"scientific_signoff":"PENDING_AUTHOR",
    "python_numpy_pandas_scipy":{a:version(a) for a in ("numpy","pandas","scipy")},
    "role":"file, count, lineage, fixture and figure reproducibility only"
})
print("TECHNICAL_QA",args.phase,len(tests),"passed",flush=True)
