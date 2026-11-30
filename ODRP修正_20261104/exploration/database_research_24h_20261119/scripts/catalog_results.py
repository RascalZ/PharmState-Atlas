from common import *
import argparse

p=argparse.ArgumentParser()
p.add_argument("--allow-reference-hold",action="store_true")
ag=p.parse_args()

ind=read(TABLE/"independent_unit_qualification.csv")
ref_file=TABLE/"matched_reference_summary.csv"
ref=read(ref_file) if ref_file.is_file() else None
rr=read(TABLE/"r3_study_summary.csv")
r4=read(TABLE/"known_state_donor_model_pairs.csv")
arc=read(TABLE/"r1_study_qualification.csv")
model_columns=["dataset_id","model","n_registered_units","n_registered_donors","n_registered_cells_or_nuclei",
               "n_main_units","n_main_donors","n_main_cells_or_nuclei","effect_use","assay_scale","qualified_use",
               "boundary","original_source"]
arc.columns=model_columns
arc["this_turn"]="Existing eligibility and support preserved"
arc.loc[arc.dataset_id.eq(HCMI),"this_turn"]="Figshare v3 author putative malignant subset verified; coverage varies by unit and arm"
arc.loc[arc.dataset_id.eq(GBM),"this_turn"]="Donor-by-signature and method depth-support audit"
arc.loc[arc.dataset_id.eq(PDAC),"this_turn"]="Krieger author cell-cluster map unavailable; fixed scores and co-low receipts unchanged"
verified=ind[ind.status.eq("PASS")]
summary=pd.DataFrame([dict(dataset_id="GSE214295",
 model="Human pancreatic cancer PDO, three GEO-matched primary/PDO pairs; PDO only",
 n_registered_units=len(ind),n_registered_donors=ind.donor_id.nunique(),n_registered_cells_or_nuclei=verified.n_cells.sum(),
 n_main_units=len(verified),n_main_donors=verified.donor_id.nunique(),n_main_cells_or_nuclei=verified.n_cells.sum(),
 effect_use="Three fixed cycle M1 signatures; completeness assessed per endpoint",
 assay_scale="author 10x 3' v3.1 Cell Ranger integer UMI",
 qualified_use="Small independent descriptive direction check",
 boundary="Clinical pretreatment, exact passages and global cell malignancy unresolved; fixed full apoptosis coverage HOLD",
 original_source="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214295",
 this_turn="Three named culture units compared, without primary tumour matrices or external donor pooling")])
write("study_overview.csv",pd.concat([arc,summary],ignore_index=True))
psrc=HIST/"tables/score_stability.csv"
ps=read(psrc)
ps=ps[ps.family.eq("real")&ps.comparison.eq("PRISM_vs_CTRP")].copy()
assert len(ps)==24 and ps.pdo_id.nunique()==12 and ps.method.nunique()==2
ps=ps.assign(dataset_id=PDAC,donor_id=PDAC+"::"+ps.pdo_id,drug="paclitaxel",
             signature_source="PRISM vs CTRP",version="Q25/Q75",
             signature_id="sig-21250 vs sig-20980",source_file=diskpath(psrc))
assert abs(ps.loc[ps.method.eq("bcs"),"S_jaccard"].median()-.101)<.001
write("prior_paclitaxel_source_membership.csv",ps)
pcsrc=HIST/"tables/primary_empirical_comparisons.csv"
write("prior_paclitaxel_control_summary.csv",read(pcsrc).assign(drug="paclitaxel",source_file=diskpath(pcsrc)))

candidates=[
 ("GSE214295","SELECTED_R3; R4_full_HOLD","Three human paired primary tumours and untreated organoid samples. Author Cell Ranger count tar available locally. 3/3 PDOs verified. GPX1 absent by symbol and stable ID, so full apoptosis 158/159."),
 ("GSE297148","EXCLUDE_not_third_independent_study","Same study used to form the co-low observation. Other libraries or metastases may repeat existing donors."),
 ("GSE202051","NOT_SELECTED_design_limit","Cached GEO series contains primary-tumour nuclei and cultured labelled models. The inspected 010orgCRT organoid is a treated donor context, not a matched three-donor baseline panel."),
 ("GSE240649","NOT_SELECTED_design_limit","GEO inspected design uses one named line 220523pk and repeated oxygen conditions. Passage switches/replicates cannot increase donors."),
 ("GSE114454","HOLD_original_repair_schedule","Earlier project baseline deferred this Drop-seq candidate. Curated compatible input and donor/culture linkage not released in the fixed branch."),
 ("GSE173339","NOT_SELECTED_design_limit","PDO-1 early and late are one named line with repeated cultures. Remaining cohorts involve clonal and temporal contexts."),
 ("GSE253559","NOT_SELECTED_design_limit","PC52_Organoid in cached sample metadata, series contrasts co-cultures and different compartments. No comparable multiple-donor monoculture panel was documented in the selected files."),
 ("GSE246812","NOT_SELECTED_no_adapter","MULTIseq PDO and CAF study can be a future candidate. Group, donor and stable count demultiplexing were not qualified for this branch."),
 ("GSE249670","NOT_SELECTED_no_adapter","Fused pancreatic cancer organoid and supporting hiPSC-derived cell co-culture. No separately verified multi-donor same baseline PDO source for this panel."),
 ("GSE296813","NOT_SELECTED_one_study_cap","Potential existing tumour organoid controls and ICM conditions. Chosen public baseline GSE214295 has verified study pairing and local original counts. No outcomes for GSE296813 screened."),
 ("GSE337246","NOT_SELECTED_one_study_cap","Organoid scRNA study with perturbation/barcode background. Independent untreated mapped PDO inputs were not adapted before choosing the single study."),
 ("GSE156405","EXCLUDE_material","Human pancreatic biopsy single cells are tumour specimens rather than PDO cultures."),
 ("GSE229006","NOT_SELECTED_material","Intronic variants / iCELL8. Donor-level compatible PDO UMI adaptation not established."),
 ("GSE318413","EXCLUDE_material","PDX peritoneal dissemination design, different cultured model and host setting."),
]
historic=read(IND/"metadata/GEO_search_candidates.csv")
titles=historic.drop_duplicates("accession").set_index("accession").title.to_dict()
write("independent_metadata_screen.csv",[
 {"dataset_id":q,"title":titles.get(q,""),"decision":m,"fact_and_disposition":reason,
  "metadata_origin":"existing candidate roster + official GEO/source paper target lookup",
  "official_locator":f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={q}",
  "historic_roster":diskpath(IND/"metadata/GEO_search_candidates.csv"),"association_screened":q=="GSE214295"}
 for q,m,reason in candidates
])
def decision(task,status,result,den,reason,file,scope):
    return {"topic":task,"status":status,"actual_result":result,"denominator":den,"exception_or_condition":reason,
            "evidence_file":file,"permitted_statement_or_stop":scope,"technical_qa":"see checks",
            "author_scientific_signoff":"PENDING"}
out=[
 decision("R1 original and added cohorts","GO","Seven prior cohorts and one added PDO study documented by role",
  "original 5 + 2 newer directional studies + GSE214295 only","CRC TPM/88 cells per unit. HCMI 0110 NOS, distinct assay.",
  "tables/study_overview.csv","Use explicit models and donor counts"),
 decision("R3 donor-paired effects and membership","GO","Report shared and differing directions with Jaccard and cell support",
  "324 original unit/signature rows; 148 original donor/signature rows","Original 0/24 and 0/9 unchanged. Same RNA scored twice.",
  "tables/r3_donor_pairs.csv","Partial cross-study direction evidence; grouped cells often differ"),
 decision("R3 new GBM erlotinib","HOLD","0/4 per method estimates",
  "four donors per method","8539 <400 finite; 8673/8977/9057 below ≥100 S/R after depth intersection",
  "tables/new_gbm_support_steps.csv","Retain missing direction and exact gate; no opposite effect asserted"),
 decision("R3 5-FU","GO","Unadjusted cross-study direction difference, with method-specific donor disagreement",
  "Krieger 12/12 and GSE173278 7/10 per method","Cannot separate assays, culture and tumour type; no matching archived M1 for 5-FU",
  "tables/five_fu_donor_pairs.csv","Limit to observed M0 means and direction counts"),
 decision("R3 independent GSE214295","GO","All three fixed cycle directions supported by both methods, full and reduced",
  "each comparison 3/3; 18 full and 18 reduced analytic slots","A single PDO institute/study, small n. Predefined direction check; clinical context differs.",
  "tables/independent_cycle_summary.csv","Add separate small direction check"),
 decision("R4 HCMI author-state mapping and GLS","GO","All released author labels map one-to-one; GLS-level proportions available in four donors each method",
  "27,961/37,829 input nuclei mapped; 8 method-by-donor GLS comparisons","Putative malignant subset; arm-specific unmatched; 0110 and 0078 UCell GLS differences near zero",
  "tables/known_state_paired_descriptives.csv","Use descriptive author-state composition and localized GLS differences"),
 decision("R4 HCMI state-adjusted binary model","HOLD","0/8 comparable multi-state models",
  "4 donors × 2 methods","Each has only GLS qualifying; MOS/PLS state-specific arm sample sizes below 100",
  "tables/known_state_donor_model_pairs.csv","Known-state sufficiency remains unresolved; preserve all raw proportions"),
 decision("R4 Krieger author state","HOLD","Verified barcode-state annotations unavailable",
  "12 donors; planned 24 method positions","Supplementary Table 5 per PDO counts, published UMI files and restricted EGA entry",
  "Krieger_states_source_audit.md","Scope HCMI state observation to its study; retain p100 divergence"),
 decision("R4 independent full endpoint GSE214295","HOLD","Fixed apoptosis coverage 158/159 for all PDOs",
  "0/3 per method","GPX1 symbol and matching exact native gene ID absent in fixed count files",
  "tables/independent_input_coverage.csv","No new third-source complete co-low estimate"),
 decision("R4 validated drug specificity or subtype claim","NO-GO","Exploratory association on shared expression and discrepant state coverage",
  "two originally evaluated pancreatic studies; no confirmatory prospective joint dose endpoint",
  "Earlier measured AUC predictor gate failed; conditional state comparability restricted",
  "tables/known_state_donor_model_pairs.csv","Retire the standalone drug-specific mechanism/subtype claim"),
]
if ref is not None:
    real_desc="; ".join(f"{i.dataset_id} {i.method}: {i.n_reaches}/{i.n_eligible_draws}"
                        for i in ref.itertuples())
    out.append(decision("R4 matched-reference finite diagnostic","GO",real_desc,
        "planned 99 references, independently paired sets per study/method",
        "Feature, detection, cycle and readout overlap matched. Reference distributions have restricted scope.",
        "tables/matched_reference_summary.csv","Report each study/method; limited empirical reference, not a drug effect"))
elif ag.allow_reference_hold:
    out.append(decision("R4 matched-reference finite diagnostic","HOLD","Full comparable reference summary unavailable",
        "planned 99","Check preserved execution logs and real replay","checks/matched_generation.json",
        "Retain completed input and denominator checks only"))
else:
    raise RuntimeError("Reference outcomes still pending")
out.append(decision("Local database resource","GO","SQLite availability plus three exact query returns",
 "every source admitted by curated table schema","Local read-only; final publication signoff pending","checks/database_build_and_queries.json",
 "Provide query resource alongside research results"))
write("decisions.csv",out)

catalog=[
 ("R1","study_overview","Eligibility, model, donor and unit scope","","Study-only source links and latest C001–C009"),
 ("R2","r3_unit_pairs","Original group finite counts, tie/middle/ungroupable and intersections/unions","Fig1_R3_paired_donor_effects_and_membership","Archive branch appears separately from M1"),
 ("R2","prior_paclitaxel_source_membership","Archived source-swap per-donor Jaccard with method fixed","","Paclitaxel only; prior 4/199 and 78/199 in prior_paclitaxel_control_summary"),
 ("R3","r3_donor_pairs","New paired display: same-unit effects, overlap and own-unit versions","Fig1_R3_paired_donor_effects_and_membership","r3_input_hashes.csv and unit plan IDs"),
 ("R3","new_gbm_support_steps","Original support rows and first failing conditions","FigS1_new_GBM_comparability","Query 1 + original plan_id"),
 ("R3","five_fu_donor_pairs","Original common_raw4 unadjusted signed effects","FigS2_5FU_study_difference_and_0073","No depth-adjusted model for 5-FU"),
 ("R3/R4","hcmi_cycle_and_colow_versions","Original R3/R4 sensitivity results and separate denominators","FigS2_5FU_study_difference_and_0073","Query 2; original binary and M1 sources"),
 ("R4","known_state_paired_descriptives","Four author-labelled subsets; composition and event fractions","FigS3_HCMI_state_composition_and_GLS","Query 3 and Figshare original file IDs"),
 ("R4","known_state_donor_model_pairs","State-adjusted and baseline pair status; preserve global raw data and p100","FigS3_HCMI_state_composition_and_GLS","No state-adjusted estimates passed the frozen support gate"),
 ("R3","independent_cycle_effects","Third pancreatic source; three pre-specified fixed signatures","FigS4_GSE214295_independent_cycle","Original GEO UMI and support model definitions"),
 ("R4","independent_colow_effects","Third source fixed outcome coverage reason","","Original GPX1 exact ID coverage trace")
]
if ref is not None:
    catalog.append(("R4","matched_reference_summary","Hypothesis-limited empirical reference with all patient pairing","FigS5_oxaliplatin_matched_reference",
                    "matched_reference_real_donors.csv, matched_donor_comparisons.csv and match_balance_summary.csv"))
write("evidence_catalog.csv",[
 {"section":sec,"sqlite_table":tab,"table_file":"tables/"+tab+".csv","content":con,
  "figure_png":("figures/"+fig+".png") if fig else "","figure_pdf":("figures/"+fig+".pdf") if fig else "",
  "source_trace":loc,"access":"Local project result; verify outward-use terms per actual source"}
 for sec,tab,con,fig,loc in catalog
])

# Material realized inputs and artifact identifiers, itemized and hashed.
combined=[]
for q in sorted(CHECK.glob("*hashes.csv")):
    if q.name=="source_extra_input_hashes.csv":
        continue
    rows=read(q).to_dict("records")
    combined.extend(dict(stage=q.stem,**r) for r in rows)
extra=Sources()
for file in (PROJECT/"AGENTS.md",REPAIR/"README.md",REPAIR/"supervision/POLICY.md",REPAIR/"supervision/registry.json",
             HANDOFF/"24小时执行指令.md",HANDOFF/"HCMI_Figshare_v3_四份状态表入口.tsv",
             REPAIR/"progress/feishu_conclusion_review_20261119/飞书与R1–R4结论核对.md",
             REPAIR/"progress/oxaliplatin_known_state_minimal_plan_20261117/讨论方案.md",
             LATEST/"revised/Results_审查修订稿.md",
             LATEST/"GSE297148许可与0110组织学查证报告.md",
             IND/"metadata/GEO_search_candidates.csv",IND/"metadata/detailed_sample_metadata.csv",
             HIST/"tables/primary_empirical_comparisons.csv",
             HIST/"tables/score_stability.csv",
             PROJECT/"NEW/evidence/benchmark/data/PDAC_Krieger2021/Krieger2021_supplement.pdf",
             REPAIR/"progress/academic_increment_audit_20261116/sources/PMC8492851.xml",
             REPAIR/"progress/academic_increment_audit_20261116/sources/PMC13581597.xml"):
    extra.add(file,"study provenance, prior results or consent/role boundary")
for z in extra.records.values():
    combined.append({"stage":"additional_referenced",**z})
for k,url in [
    ("GEO third cohort","https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214295"),
    ("GEO NCBI overarching policy","https://www.ncbi.nlm.nih.gov/home/about/policies/"),
    ("Third cohort paper","https://doi.org/10.1136/gutjnl-2025-335683"),
    ("Krieger source archive","https://zenodo.org/records/5552404"),
    ("Krieger EGA access","https://www.ega-archive.org/studies/EGAS00001004661"),
    ("HCMI Figshare author data/license","https://doi.org/10.6084/m9.figshare.28410485.v3"),
    ("HCMI original paper","https://doi.org/10.1038/s41586-026-10806-y"),
]:
    combined.append({"stage":"public_author_sources","path":url,"role":k,"bytes":None,"sha256":None})
write("source_inventory.csv",combined)

en={
 "dataset_id":("Study key","ID"),"donor_id":("Within-study pseudonymous donor key","ID"),"unit_id":("Source or culture unit. Not an additional donor.","ID"),
 "method":("ucell_signed or bcs (unscaled Beyondcell)","category"),
 "signature_id":("Frozen drug gene set ID from the source library","ID"),
 "signature_source":("Response source database anchoring the gene signature","category"),
 "version":("Fixed readout version; common_raw4 includes 312 cycle genes and full non-cycle programs","category"),
 "program_version":("fixed_full: original three non-cycle expression programs","category"),
 "first_failed_step":("First archived condition rendering a new GBM comparison unavailable","category"),
 "registered_cells":("Cells/nuclei in the frozen unit before score eligibility and trimming","count"),
 "n_finite":("Cells with a finite original score in the indicated unit, signature, and method","count"),
 "effect":("Signed donor or unit contrast as specified in the table. Use model+version and effect units.","see table"),
 "state":("Author state or explicit unclassified/unmatched category","category"),
 "n_one_to_one":("Original support cells with verifiable author model + library + barcode mapping","count"),
 "n_named_state":("Mapped author putative malignant nuclei assigned one of GLS, MOS or PLS","count"),
 "coverage":("One-to-one author matches divided by original support nuclei for that arm","fraction"),
 "axis_coverage":("One-to-one author matches divided by original model expression-axis nuclei","fraction"),
 "n_S":("Number of cells from predicted high score tail in the specified support subset","count"),
 "n_R":("Number of cells from predicted low score tail in the specified support subset","count"),
 "events_S":("Three-program co-low count within S; valid zero remains zero","count"),
 "events_R":("Three-program co-low count within R; valid zero remains zero","count"),
 "n_reaches":("Eligible reference draws with gap at least as large as real, evaluated on paired donors","count"),
 "r3_cycle_M1":("Depth-adjusted cycle S−R in full or input-removed lower-dimensional readout","mean log1p(CP10k)"),
 "r4_logit_S_R_pp":("Frozen binary model standardized three-low probability difference on the indicated version","percentage points"),
 "case_locator":("Original frozen case/summary file reference, not raw contents","path"),
 "reason":("Decision boundary for the specific row; absence of estimate retained as NULL","text"),
 "figure_file":("Relative local material, or explicit archived figure description","path"),
}
dic=[]
for f in sorted(TABLE.glob("*.csv")):
    if f.stem in ("field_dictionary","donor_evidence_index"):
        continue
    frame=read(f,nrows=25)
    for c in frame.columns:
        desc=en.get(c)
        if desc is None:
            if "Jaccard" in c or "jaccard" in c:
                desc=("Intersection over union for original predicted labels in cells finite for both methods, with indicated unit averaging","fraction")
            elif c.startswith("n_") or c.endswith(("_count","_cells")):
                desc=("Number in the named eligibility, event or support scope","count")
            elif c.endswith("_pp"):
                desc=("Absolute predicted S minus R co-low difference or explicitly named comparison of differences","percentage points")
            elif c.startswith(("fraction_","rate_")):
                desc=("Proportion in the denominator identified by associated group/population columns","fraction")
            elif c.endswith(("source","locator","file","path","sha256")):
                desc=("Provenance field used to locate and validate the original evidence","text")
            else:
                desc=(c.replace("_"," ")+" within this table's listed cohort and method scope","see table")
        dic.append({"table":f.stem,"column":c,"meaning":desc[0],"unit":desc[1],"blank":"Unknown or inapplicable; never imputed to zero"})
write("field_dictionary.csv",dic)
print("RESULTS_CATALOG_WRITTEN",len(dic),"fields")
