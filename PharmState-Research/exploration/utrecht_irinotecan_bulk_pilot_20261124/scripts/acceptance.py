"""Verify identities, independent score round-trip, separate endpoint totals and optional real folds."""

import platform
from collections import Counter

import matplotlib
import numpy as np
import openpyxl
import pandas as pd
import scipy
from common import (
    AUD,
    PROJECT,
    R3,
    TAB,
    TASK,
    approved_scope,
    check_inputs,
    getj,
    locks,
    pathkey,
    putcsv,
    putj,
    readcsv,
    sha,
    stamp,
)


def main():
    cfg = locks()
    scores = readcsv(TAB / "blind_line_scores_19.csv")
    rcheck = readcsv(AUD / "R_score_readback_19.csv")
    assert len(scores) == len(rcheck) == 19 and [r["gsm"] for r in scores] == [
        r["gsm"] for r in rcheck
    ]
    max_err = max(float(x["max_abs_difference"]) for x in rcheck)
    assert max_err < 1e-12
    old = readcsv(TAB / "array_disposition_37.csv")
    assert len(old) == 37 and Counter(x["status"] for x in old) == {
        "matched_tumor_PDO": 19,
        "tumor_RNA_without_parent_assay": 3,
        "normal_organoid_excluded": 15,
    }
    den = readcsv(TAB / "blind_donor_design_18.csv")
    primary = {r["donor"]: r for r in den}
    assert (
        len(den) == 18
        and sum(int(r["n_lines"]) for r in den) == 19
        and sum(int(r["n_s2b"]) for r in den) == 60
    )
    assert (
        primary["P19"]["gsms"] == "GSM1570190|GSM1570191"
        and primary["P19"]["line_weights"] == "0.5|0.5"
    )
    keys = readcsv(TAB / "s2b_keys_60.csv")
    assert len({(r["drug_id"], r["source_row"]) for r in keys}) == len(keys) == 60
    # Endpoint-only aggregation; no expression values enter this independent check.
    raw = pd.read_csv(TAB / "published_auc_60.csv").set_index("s2b_row").sort_index()
    source = (
        pd.read_csv(R3 / "tables/utrecht_60_auc.csv")
        .set_index("S2b_excel_row")
        .sort_index()
    )
    assert np.array_equal(raw.index, source.index) and np.allclose(
        raw.published_AUC, source.author_AUC, atol=1e-14, rtol=0
    )
    med = pd.read_csv(TAB / "line_auc_medians_19.csv").set_index("pdo").sort_index()
    agg = (
        raw.groupby("pdo")
        .published_AUC.agg(["median", "min", "max", "size"])
        .reindex(med.index)
    )
    assert np.allclose(
        agg, med[["auc_median", "auc_min", "auc_max", "n_repeats"]], atol=1e-14, rtol=0
    )
    assert len(med) == 19 and int(agg["size"].sum()) == 60
    support = readcsv(TAB / "blind_training_support.csv")
    assert len(support) == 18 * 18 and sum(not r["deleted"] for r in support) == 18
    assert all(
        int(r["training_rank"]) == int(r["training_columns"]) == 3 for r in support
    )
    assert all(
        int(r["n_train_donors"]) == (16 if r["deleted"] else 17) for r in support
    )
    counts = getj(AUD / "blind_scoring.json")
    assert counts["matrix_probes"] == counts["usable_clusters"] + sum(
        counts[k]
        for k in [
            "n_no_annotated_entrez",
            "n_multi_entrez",
            "n_single_entrez_without_symbol",
        ]
    )
    actual = approved_scope()
    models = (TAB / "real_line_predictions_19.csv").exists()
    assert actual == models, (
        "A previous scoped result and the current scope disagree. Review separately before publishing."
    )
    checked_model = None
    if actual:
        c = readcsv(AUD / "R_model_readback.csv")[0]
        assert int(c["n_s2b_rows"]) == 60 and int(c["n_model_fits"]) == 648
        assert all(float(v) < 1e-10 for k, v in c.items() if k.startswith("max_"))
        ds = readcsv(TAB / "real_donor_errors_18.csv")
        deletions = {
            row["deleted_donor"]: row
            for row in readcsv(TAB / "real_donor_deletions_18.csv")
        }
        assert set(deletions) == set(primary)
        fits = readcsv(TAB / "real_fold_models.csv")
        assert len(ds) == 18 and len(fits) == 648
        blind_folds = {(r["deleted"], r["held_out"]): r for r in support}
        assert (
            len({(r["deleted_donor"], r["held_out_donor"], r["model"]) for r in fits})
            == 648
        )
        for r in fits:
            held, omitted = r["held_out_donor"], r["deleted_donor"]
            design = blind_folds[(omitted, held)]
            train = set(r["train_donors"].split("|"))
            assert train == set(primary) - {held, omitted}
            assert (
                len(train) == int(r["n_train_donors"]) == int(design["n_train_donors"])
            )
            assert int(r["n_train_lines"]) == sum(
                int(primary[d]["n_lines"]) for d in train
            )
            assert int(r["n_test_lines"]) == int(primary[held]["n_lines"])
            assert np.isclose(float(r["train_donor_weight_sum"]), len(train))
            for var in ["C"] if r["model"] == "C" else ["C", "S"]:
                assert np.isclose(
                    float(r[f"center_{var}"]),
                    float(design[f"train_{var}_mean"]),
                    rtol=0,
                    atol=1e-12,
                )
                assert np.isclose(
                    float(r[f"scale_{var}"]),
                    float(design[f"train_{var}_sd"]),
                    rtol=0,
                    atol=1e-12,
                )
        checked_model = c
    donor_status = []
    for x in den:
        d = dict(x)
        d.update(
            complete_predictors=int(x["n_lines"]),
            fit_status="exploratory_estimate" if actual else "pending_scientific_scope",
            mae_cycle=None,
            mae_cycle_signature=None,
            delta=None,
            mae_cycle_after_deletion=None,
            mae_cycle_signature_after_deletion=None,
            delta_after_revalidation=None,
            delta_all_donors=None,
            change_from_full=None,
        )
        if actual:
            est = next(v for v in ds if v["donor"] == x["donor"])
            for k in ("mae_cycle", "mae_cycle_signature", "delta"):
                d[k] = est[k]
            red = deletions[x["donor"]]
            d["mae_cycle_after_deletion"] = red["mae_cycle"]
            d["mae_cycle_signature_after_deletion"] = red["mae_cycle_signature"]
            for k in (
                "delta_after_revalidation",
                "delta_all_donors",
                "change_from_full",
            ):
                d[k] = red[k]
        donor_status.append(d)
    putcsv(TAB / "donor_review_18.csv", donor_status)
    checked = {
        k: v["sha256"]
        for k, v in cfg["inputs"].items()
        if k not in ("release_at_freeze", "errata_at_freeze")
    }
    check_inputs(*checked)
    used = [
        ("database-lookup", "GEO/S2/source identity and traceable linkage"),
        (
            "statistical-analysis",
            "donor weighting, fold support and synthetic/real boundary",
        ),
        ("scientific-visualization", "donor-level supplement figure"),
    ]
    skill = []
    for name, purpose in used:
        p = PROJECT / ".agents/skills" / name / "SKILL.md"
        skill.append(
            {"name": name, "purpose": purpose, "path": pathkey(p), "sha256": sha(p)}
        )
    putj(
        AUD / "acceptance.json",
        {
            "checked_at": stamp(),
            "protocol_sha256": sha(TASK / "protocol.json"),
            "authorisation": getj(AUD / "scientific_scope.json"),
            "versions": {
                "python": platform.python_version(),
                "numpy": np.__version__,
                "pandas": pd.__version__,
                "scipy": scipy.__version__,
                "openpyxl": openpyxl.__version__,
                "matplotlib": matplotlib.__version__,
            },
            "source_files_unchanged": len(checked),
            "all_arrays": len(old),
            "parent_drug_rows": len(keys),
            "pdo": len(scores),
            "donors": len(den),
            "independent_R_score_max_abs_diff": max_err,
            "independent_medians_matched": 19,
            "full_rank_C_plus_S_fold_designs": 324,
            "scope_real_model_evaluated_donors": 18 if actual else 0,
            "fits_matched_to_frozen_blind_fold_design": len(fits) if actual else 0,
            "independent_R_model": checked_model,
            "skills": skill,
            "scope_note": "Task-local technical records; this task is outside supervision registry.",
        },
    )
    print(
        "Verified:",
        len(scores),
        "arrays;",
        len(keys),
        "raw row keys;",
        len(den),
        "donors. Real donor evaluations:",
        18 if actual else 0,
    )


if __name__ == "__main__":
    main()
