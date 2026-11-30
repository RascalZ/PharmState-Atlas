"""Create the protocol and source hash lock once, before scoring. Never replace them."""

from common import (
    CHIP,
    EXPL,
    FROZEN_MAP,
    MATRIX,
    ORG,
    R1,
    R3,
    R4,
    REPAIR,
    S2,
    TASK,
    VERSION,
    getj,
    locks,
    pathkey,
    putj,
    sha,
    stamp,
)


def main():
    lock = TASK / "protocol.json"
    if lock.exists():
        locks()
        return
    inputs = {
        "matrix": MATRIX,
        "chip_db": CHIP,
        "org_db": ORG,
        "frozen_gene_map": FROZEN_MAP,
        "cycle_gene_set": EXPL
        / "cross_cancer_state_refinement_20261110/metadata/fixed_program_gene_sets.json",
        "drug_signature_set": EXPL
        / "cross_cancer_independent_validation_20261110/assets/drug_signatures.json",
        "array_manifest": R1 / "tables/utrecht_all_arrays.csv",
        "line_manifest": R1 / "tables/utrecht_line_denominators.csv",
        "r3_counts": R3 / "tables/line_denominators.csv",
        "drug_book": S2,
        "publisher_book": R1
        / "sources/PMC6428276/NIHMS82103-supplement-Supp_Table_S2.xlsx",
        "endpoint_audit": R3 / "checks/verification.json",
        "endpoint_rows": R3 / "tables/utrecht_60_auc.csv",
        "annotation_metadata": R1 / "audit/annotation_versions.json",
        "prior_plan": R1 / "增量检验预设方案.md",
        "endpoint_report": R3 / "README.md",
        "design_simulation": R4 / "模拟简报.md",
        "release_at_freeze": REPAIR / "current_repair_release.json",
        "errata_at_freeze": REPAIR
        / getj(REPAIR / "current_repair_release.json")["active_eligibility_errata"],
    }
    manifest = {
        k: {"path": pathkey(v), "bytes": v.stat().st_size, "sha256": sha(v)}
        for k, v in inputs.items()
    }
    assert (
        manifest["drug_book"]["sha256"]
        == manifest["publisher_book"]["sha256"]
        == getj(R3 / "checks/verification.json")["source_sha256"][
            next(
                k
                for k in getj(R3 / "checks/verification.json")["source_sha256"]
                if k.endswith(".xlsx")
            )
        ]
    )
    assert (
        manifest["matrix"]["sha256"]
        == getj(MATRIX.with_name(MATRIX.name + ".receipt.json"))["sha256"]
    )
    versions = getj(inputs["annotation_metadata"])
    assert manifest["chip_db"]["sha256"] == versions["chip"]["sha256"]
    assert manifest["org_db"]["sha256"] == versions["organism_database_sha256"]
    method = {
        "frozen_at": stamp(),
        "protocol": VERSION,
        "study": "van de Wetering et al., Cell 2015, DOI 10.1016/j.cell.2015.03.053",
        "unit": "GSE64392/GPL16686; tumor PDO only; 18 donors, 19 lines; P19a/P19b one donor",
        "scope": "Outcome-blind identity and scoring diagnostics; joint outcome modelling only after scoped scientific authorisation",
        "gene_universe": "Numeric matrix clusters finite on all 37 author arrays; exactly one non-null Entrez in hugene20sttranscriptcluster.db 8.8.0; official symbol in org.Hs.eg.db 3.19.1. Median intensity of qualifying clusters per official symbol on each array; no subsequent transformations of intensity.",
        "predictors": "Average ties. Within-array fractional rank = one-based mean rank divided by number of background genes. C = unweighted mean of 158 observed cycle genes. S = mean of 238 observed sig-20898 up genes minus mean of 228 observed down genes. No outcome selection, no replacement genes, no zeros for omissions.",
        "endpoint": "Drug_ID 1088; author S2b single-agent parent irinotecan; published 6-day relative viability AUC, higher = more residual viability. Median of finite repeats within line; also publish record count, min and max. Retain original direction, no re-integration, no clipping.",
        "validation": "Same eligible lines in both intercept-containing linear models, C vs C+S. Hold out entire donor; every training donor total weight 1 and every validation donor total weight 1. Center and scale predictors within training fold using donor weights; do not refit the author's upstream RMA. Standardization is predictor-only. No tuning, thresholds, post hoc exclusion, p-values or clipping predictions.",
        "estimand": "Donor-equal held-out absolute error, mean of the line errors within donor. Delta = MAE_cycle - MAE_cycle_signature. Delete one donor including all its lines; repeat the entire grouped validation, no reuse of predictions.",
        "failures": "A missing C,S,AUC excludes that line from both models. Report every exclusion. Report zero variance or rank-deficient training fold. With a failed fold do not quote a complete-18-donor MAE.",
        "assay_link": "Same published line. Same passage, aliquot, well, exact time relative to drug assay and technical replicates' run identities not traceable. GEO two days untreated standard medium; do not equate with matched dosing time.",
        "published_preprocessing": "GEO reports Affy Power Tools rma_sketch processed CELs. Published common normalization parameters/training reference are not recoverable from the matrix; validation conditional on the published expression scale.",
        "references": {
            "geo": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE64392",
            "geo_matrix": getj(MATRIX.with_name(MATRIX.name + ".receipt.json"))["url"],
            "S2": "https://ars.els-cdn.com/content/image/1-s2.0-S0092867415003736-mmc3.xlsx",
            "methods": "https://ars.els-cdn.com/content/image/1-s2.0-S0092867415003736-mmc7.pdf#page=17",
            "archive": "https://www.ebi.ac.uk/biostudies/studies/S-EPMC6428276",
        },
        "inputs": manifest,
    }
    putj(lock, method)
    (TASK / "protocol.sha256").write_text(sha(lock) + "\n", encoding="ascii")
    print(sha(lock))


if __name__ == "__main__":
    main()
