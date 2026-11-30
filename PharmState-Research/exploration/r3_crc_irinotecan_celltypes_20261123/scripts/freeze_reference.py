"""Freeze one normal-colon PDO classifier before fitting or touching target outcomes."""
from author_audit import soft
from common import *

REF=IN/"reference"
META=REF/"extracted"
OBJECT="GSM9367085_sunbio_3_donor_3_atlas.Robj.gz"
ALT="GSE313368_Injury_Merge_Small.Robj.gz"
STUDY="https://www.nature.com/articles/s41467-025-68247-6"
SERIES="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313368"
GSM="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9367085"
CURATED="Reference study's final_annotations, based on tissue anchor labels and marker review"
MAP={
    "Colonocyte_Immature":"absorptive","Colonocyte_Mature":"absorptive",
    "Goblet_Immature":"goblet","Goblet_Mature":"goblet","Stem":"stem",
    "Enteroendocrine":"enteroendocrine",
    "Transit_Amplifying":"other","M_Cell":"other","Tuft":"other",
}
PANEL={
    "absorptive":"CA1 CA2 CA4 SLC26A3 KRT20 FABP1 FABP2 AQP8 ALPI SI CEACAM7 SLC9A3 CLDN8 HMGCS2 SLC51A SLC51B UGT1A8 GUCA2A GUCA2B TMIGD1 MEP1A SLC5A1 ALDOB SLC39A5",
    "goblet":"MUC2 TFF1 TFF3 SPINK4 ZG16 AGR2 CLCA1 FCGBP ITLN1 MUC5B SPDEF RETNLB BCAS1 SPINK1 WFDC2 GALNT6 AGR3 MUC17",
    "stem":"LGR5 ASCL2 SMOC2 OLFM4 EPHB2 LRIG1 RGMB FZD7 RNF43 AXIN2 SOX9 MEX3A CD44 LECT2 SLC12A2 SLC7A5 KIAA1324 BMI1",
    "enteroendocrine":"CHGA CHGB PYY GCG PCSK1 PCSK2 NEUROD1 TPH1 INSM1 RFX6 NEUROG3 FEV SCT TAC1 NTS SST GIP CPE SCG2 SCG3 SCG5",
    "other":"POU2F3 TRPM5 AVIL PLCG2 BMX ALOX5 SPIB GP2 CCL20 TNFAIP2 MARCKSL1",
}
PHASE={"MKI67","PCNA","TOP2A","CDK1","CCNB1","CCNB2","CDKN3","BIRC5","UBE2C","TYMS",
       "RRM2","MCM2","MCM3","MCM4","MCM5","MCM6","MCM7","STMN1","HIST1H4C","TUBA1B"}
PROTOCOL=TASK/"reference_protocol.json"

def cohort():
    m=read(META/(OBJECT+"_metadata.csv.gz"),low_memory=False)
    scope=m.experiment.eq("Experiment 1") & m.perturbation.eq("No_Cytomix")
    c=m.loc[scope,["ref_cell","assignment","perturbation","donor_perturbation",
                  "HTO_classification.global","final_annotations"]].copy()
    assert len(c)==3264 and not c.ref_cell.duplicated().any()
    assert c["HTO_classification.global"].eq("Singlet").all()
    assert c.donor_perturbation.eq(c.assignment+"_No_Cytomix").all()
    assert set(c.assignment)=={"DNW9","DNW14","DNW15"} and set(c.final_annotations)==set(MAP)
    c["truth"]=c.final_annotations.map(MAP)
    return c

def main():
    if PROTOCOL.exists():
        x=load(PROTOCOL)
        verify(x["frozen_inputs"])
        print("REFERENCE_PROTOCOL_REUSE",x["date_and_time_beijing"])
        return
    frozen=fixed()
    assert load(CHECK/"author_gate.json")["n_unique_author_matches"]==0
    drug=IND/"assets/all11_drug_signatures.json"
    gene=IND/"assets/proposed_program_gene_sets.json"
    sc=REF/"seurat_2019_cycle.txt"
    dl=load(CHECK/"reference_microwell_download.json")
    assert dl["status"]=="PASS" and sha(REF/OBJECT)==dl["sha256"]
    m=cohort()
    alt=read(META/(ALT+"_metadata.csv.gz"),low_memory=False)
    a=alt[alt.perturbation.eq("Control") & alt.donor_perturbation.eq(alt.assignment+"_Control")]
    counts=pd.concat([
        m.groupby(["assignment","final_annotations"]).size().rename("n_cells").reset_index().assign(source="GSM9367085 Experiment 1 No_Cytomix"),
        a.groupby(["assignment","final_annotations"]).size().rename("n_cells").reset_index().assign(source="GSE313368 injury exact Control")
    ],ignore_index=True)
    write(TAB/"reference_candidate_label_counts.csv",counts)
    link=soft(REF/"GSE313368_family.soft.gz")["^SAMPLE","GSM9367085"]
    assert link["!Sample_title"]==["Microwell Experiment 1"] and link["!Sample_source_name_ch1"]==["colon organoid"]
    assert any(OBJECT in url for k,v in link.items() if k.startswith("!Sample_supplementary_file") for url in v)
    ss=load(drug)
    union={g for r in ss for k in ("up","down") for g in r[k]}
    full,reduced=[set(load(gene)["cycle_program"][k]) for k in reversed(VERSIONS)]
    cycle_reference=set(sc.read_text("utf-8-sig").split())|PHASE
    assert len(ss)==11 and len(union)==4398 and len(full)==312 and full-union==reduced and len(reduced)==164
    assert all(g not in PHASE for v in PANEL.values() for g in v.split())
    features=pd.DataFrame([{"class":k,"gene":g,"excluded_cycle312":g in full,
          "excluded_drug11":g in union,"excluded_known_phase":g in cycle_reference}
          for k,gs in PANEL.items() for g in gs.split()])
    assert not features.gene.duplicated().any()
    features["retained_before_axes"]=~features[["excluded_cycle312","excluded_drug11","excluded_known_phase"]].any(axis=1)
    write(REF/"proposed_features_audit.csv",features)
    kept=features[features.retained_before_axes][["gene","class"]]
    write(REF/"fixed_features.csv",kept)
    write(REF/"qualified_control_cells.csv",m)
    priors=[drug,gene,sc,REF/OBJECT,META/(OBJECT+"_metadata.csv.gz"),REF/"GSE313368_family.soft.gz",
            REF/"Capeling_code_tree.json",TAB/"reference_candidate_label_counts.csv",
            REF/"proposed_features_audit.csv",REF/"fixed_features.csv",REF/"qualified_control_cells.csv",
            CHECK/"author_gate.json",CHECK/"protocol_freeze.json"]
    save(PROTOCOL,{
        "date_and_time_beijing":now(),"scope":"Frozen before any target type prediction and any type-specific RNA effect.",
        "target_accession":"GSE294559","role":"External reference-inferred exploratory labels, N-PDO only",
        "reference":{"accession":"GSE313368/GSM9367085","dataset_url":SERIES,"sample_url":GSM,
           "article":STUDY,"raw_object":OBJECT,"archive_url":dl["source"],
           "metadata_filter":"Experiment 1, No_Cytomix, HTO singlet, exact DNW assay donor assignment",
           "donors":sorted(m.assignment.unique()),"cells":len(m),"truth_column":"final_annotations","truth_basis":CURATED,
           "selection_reason":"GSM9367085 exact controls contain goblet labels in every donor (109–165), while injury exact controls contain 4–31 across four donors. Choose the documented, comparably cultured control dataset with truth support for more lineages in each leave-one-donor-out fold. Chosen from labels/counts only. No combining or substituting a source after holdout evaluation.",
           "condition_caveat":"Microwell single-cell RNA, EGF withdrawal for differentiation, external controls with culture and assay differences from GSE294559 adjacent-derived snRNA."},
        "tumor":"HOLD_NO_SOURCE_APPROPRIATE_INDEPENDENT_TRUTH. No normal classifier transfer. Published tumour NMF/author projections, Wang major compartments and Uhlitz numeric programs do not yield independently verifiable epithelial subtype assignments for this use.",
        "map":MAP,"named_types":["absorptive","goblet","stem","enteroendocrine"],
        "nontarget_classes":["Transit_Amplifying","M_Cell","Tuft"],
        "biological_basis":{"absorptive":"differentiated absorptive colonocyte, merged within mature/immature series",
          "goblet":"mucin secretory lineage, merged within mature/immature series",
          "stem":"stem/progenitor identity panel with explicit exclusion of phase genes. Separate cycling TA truth in training nuisance class",
          "enteroendocrine":"endocrine secretory lineage, not based on proliferation",
          "other":"rejection class. TA is cycle-linked; insufficient comparability and abundance of other minor lineages"},
        "features":{"n_drug_union":len(union),"n_full_cycle":len(full),"n_main_cycle":len(reduced),
          "rule":"Exclude full cycle312, all 11 signed input lists and Seurat S/G2M plus explicit phase markers. Use proposed features only if unique in the GEX axis of every target N unit and counted in at least two training donors. Feature retention by expression is recalculated within each fold using only its training donors.",
          "count_detect_min_per_training_donor":5,"min_donors_detected":2,
          "min_eligible_markers_per_named_lineage":5,
          "normalization":"log1p(1000 * panel UMIs / allowed panel total); only these panel genes define the denominator. Z-standardize using weighted training moments; constant variances floor at 1e-6."},
        "estimator":{"kind":"multinomial ridge logistic via scipy L-BFGS-B", "ridge":0.025,
          "weighted":"Training donors equal within each truth class and classes given equal total mass. Add fixed L2 on feature coefficients, none on intercept.",
          "probability_min":0.65,"margin_min":0.18,"panel_any_detect_min":4,"positive_winner_markers_min":2,
          "holdout":{"unit":"PDO donor, all nuclei of that donor excluded from fitting and preprocessing",
             "named_truth_cells_min_per_donor":30,"truth_supported_donors_min":2,
             "pooled_precision_min":0.75,"pooled_recall_min":0.45,
             "heldout_predicted_cells_min_per_donor":20,"heldout_precision_min":0.60,
             "precision_supported_donors_min":2,
             "rule":"A named lineage must clear all thresholds. Recall counts rejects as errors. Reject ambiguous, unsupported, and nuisance calls as unknown; never renormalize among labels passing validation."}},
        "known_parent_replay_only":frozen["time_beijing"],
        "frozen_inputs":[attest(p) for p in priors]})
    record("normal_reference_plan","frozen",{"reference":"GSE313368/GSM9367085","donors":3,"cells":3264},
           ("database-lookup","statistical-analysis"))
    print("REFERENCE_PROTOCOL_FROZEN",len(kept),kept["class"].value_counts().to_dict())

if __name__=="__main__":
    main()
