"""Prespecified donor-equal leave-one-donor-out predictions and whole-donor influence."""

import re
import sys
from collections import Counter

import numpy as np
from common import (
    AUD,
    R4,
    TAB,
    VERSION,
    approved_scope,
    check_inputs,
    locks,
    pathkey,
    putcsv,
    putj,
    readcsv,
    stamp,
)


def ordered(ids):
    return sorted(set(ids), key=lambda s: (int(re.search(r"\d+", s)[0]), s))


def folds(lines, omitted=""):
    lines = [r for r in lines if r["donor"] != omitted]
    who = np.array([r["donor"] for r in lines])
    x = np.array([[r["C"], r["S"]] for r in lines], dtype=float)
    y = np.array([r["y"] for r in lines], dtype=float)
    assert (
        np.isfinite(x).all()
        and np.isfinite(y).all()
        and len({r["pdo"] for r in lines}) == len(lines)
    )
    predictions = []
    summaries = []
    fits = []
    for held in ordered(who):
        tr = who != held
        train = who[tr]
        units = Counter(train)
        w = np.array([1 / units[d] for d in train])
        assert (
            np.isclose(w.sum(), len(units))
            and held not in units
            and omitted not in train
        )
        scale = np.sqrt(w)
        both = []
        for idx, label in [(slice(0, 1), "C"), (slice(0, 2), "C_plus_S")]:
            trainx = x[tr, idx]
            mu = np.average(trainx, axis=0, weights=w)
            sd = np.sqrt(np.average((trainx - mu) ** 2, axis=0, weights=w))
            if not (sd > 0).all():
                raise ValueError(
                    f"Zero-variance predictor; deleted {omitted}, held out {held}, model {label}"
                )
            A = np.column_stack([np.ones(len(w)), (trainx - mu) / sd])
            design = A * scale[:, None]
            beta, _, rank, _ = np.linalg.lstsq(design, y[tr] * scale, rcond=None)
            if rank != design.shape[1]:
                raise ValueError(
                    f"Rank deficiency; deleted {omitted}, held out {held}, model {label}"
                )
            new = np.column_stack([np.ones((~tr).sum()), (x[~tr, idx] - mu) / sd])
            both.append(new @ beta)
            fits.append(
                {
                    "deleted_donor": omitted,
                    "held_out_donor": held,
                    "model": label,
                    "n_train_donors": len(units),
                    "n_train_lines": len(w),
                    "n_test_lines": int((~tr).sum()),
                    "train_donor_weight_sum": w.sum(),
                    "train_donors": "|".join(ordered(train)),
                    "center_C": mu[0],
                    "scale_C": sd[0],
                    "center_S": mu[1] if len(mu) > 1 else "",
                    "scale_S": sd[1] if len(sd) > 1 else "",
                    "intercept": beta[0],
                    "coef_C": beta[1],
                    "coef_S": beta[2] if len(beta) > 2 else "",
                    "matrix_rank": int(rank),
                    "condition": np.linalg.cond(design),
                }
            )
        pa, pb = both
        err_a, err_b = np.abs(y[~tr] - pa), np.abs(y[~tr] - pb)
        for j, i in enumerate(np.flatnonzero(~tr)):
            r = lines[i]
            predictions.append(
                {
                    "pdo": r["pdo"],
                    "donor": held,
                    "gsm": r["gsm"],
                    "n_repeats": r["n_repeats"],
                    "s2b_rows": r["s2b_rows"],
                    "cycle_rank": r["C"],
                    "signature_rank": r["S"],
                    "auc_median": r["y"],
                    "auc_min": r["auc_min"],
                    "auc_max": r["auc_max"],
                    "prediction_cycle": pa[j],
                    "prediction_cycle_signature": pb[j],
                    "ae_cycle": err_a[j],
                    "ae_cycle_signature": err_b[j],
                    "delta": err_a[j] - err_b[j],
                    "line_weight_in_donor": 1 / len(err_a),
                }
            )
        summaries.append(
            {
                "donor": held,
                "n_lines": len(pa),
                "pdos": "|".join(r["pdo"] for r in lines if r["donor"] == held),
                "n_repeats": sum(r["n_repeats"] for r in lines if r["donor"] == held),
                "mae_cycle": err_a.mean(),
                "mae_cycle_signature": err_b.mean(),
                "delta": (err_a - err_b).mean(),
            }
        )
    return predictions, summaries, fits


def results(lines):
    predictors, donors, fits = folds(lines)

    def average(rows, key):
        return float(np.mean([r[key] for r in rows]))

    mae0 = average(donors, "mae_cycle")
    mae1 = average(donors, "mae_cycle_signature")
    delta = mae0 - mae1
    assert np.isclose(delta, average(donors, "delta"))
    influence = []
    for d in donors:
        _, red, ef = folds(lines, d["donor"])
        a = average(red, "mae_cycle")
        b = average(red, "mae_cycle_signature")
        influence.append(
            {
                "deleted_donor": d["donor"],
                "deleted_pdos": d["pdos"],
                "deleted_lines": d["n_lines"],
                "remaining_donors": len(red),
                "remaining_lines": len(lines) - d["n_lines"],
                "mae_cycle": a,
                "mae_cycle_signature": b,
                "delta_after_revalidation": a - b,
                "delta_all_donors": delta,
                "change_from_full": (a - b) - delta,
                "strict_sign_flip": bool(delta * (a - b) < 0),
            }
        )
        fits.extend(ef)
    minus = [r["delta_after_revalidation"] for r in influence]
    out = {
        "n_donors": len(donors),
        "n_lines": len(lines),
        "mae_cycle": mae0,
        "mae_cycle_signature": mae1,
        "delta": delta,
        "n_improved": sum(1 for r in donors if r["delta"] > 0),
        "n_worse": sum(1 for r in donors if r["delta"] < 0),
        "n_equal": sum(1 for r in donors if r["delta"] == 0),
        "donor_delta_range": [
            min(r["delta"] for r in donors),
            max(r["delta"] for r in donors),
        ],
        "delete_min": min(minus),
        "delete_max": max(minus),
        "delete_flip_count": sum(r["strict_sign_flip"] for r in influence),
        "most_influential": max(influence, key=lambda r: abs(r["change_from_full"]))[
            "deleted_donor"
        ],
    }
    return predictors, donors, fits, influence, out


def synthetic_check():
    ref = readcsv(R4 / "tables/example_19_synthetic_lines.csv")
    rr = [
        {
            "pdo": r["culture"],
            "donor": r["donor"],
            "gsm": "",
            "C": float(r["cycle"]),
            "S": float(r["signature"]),
            "y": float(r["synthetic_outcome"]),
            "n_repeats": 1,
            "s2b_rows": "",
            "auc_min": "",
            "auc_max": "",
        }
        for r in ref
    ]
    pred, _, _, influence, s = results(rr)
    prev = {r["culture"]: r for r in ref}
    errors = [
        abs(v[k] - float(prev[v["pdo"]][k]))
        for v in pred
        for k in ("prediction_cycle", "prediction_cycle_signature")
    ]
    old = readcsv(R4 / "tables/example_18_deletions.csv")
    err_max = max(
        abs(a["delta_after_revalidation"] - float(b["delta_after_full_revalidation"]))
        for a, b in zip(influence, old, strict=True)
        if a["deleted_donor"] == b["deleted_donor"]
    )
    assert [a["deleted_donor"] for a in influence] == [b["deleted_donor"] for b in old]
    assert (
        max(errors) < 1e-12
        and err_max < 1e-12
        and abs(s["delta"] - float(old[0]["all_donor_delta"])) < 1e-12
    )
    putj(
        AUD / "synthetic_code_check.json",
        {
            "time": stamp(),
            "kind": "synthetic example only",
            "lines": len(pred),
            "deletions": len(old),
            "max_prediction_discrepancy": max(errors),
            "max_delete_delta_discrepancy": err_max,
            "source": pathkey(R4 / "tables/example_19_synthetic_lines.csv"),
        },
    )


def real():
    locks()
    if not approved_scope():
        print(
            "Current scoped decision: outcome-blind diagnostics and endpoint audit only."
        )
        return
    check_inputs("drug_book", "matrix", "endpoint_rows", "frozen_gene_map")
    score = {r["pdo"]: r for r in readcsv(TAB / "blind_line_scores_19.csv")}
    auc = readcsv(TAB / "line_auc_medians_19.csv")
    assert {r["pdo"] for r in auc} == set(score) and len(auc) == len(score) == 19
    joined = []
    for line in auc:
        r = score[line["pdo"]]
        assert all(r[k] == line[k] for k in ("donor", "gsm", "s2b_rows")) and int(
            r["n_s2b"]
        ) == int(line["n_repeats"])
        joined.append(
            {
                "pdo": line["pdo"],
                "donor": r["donor"],
                "gsm": r["gsm"],
                "C": float(r["cycle_rank"]),
                "S": float(r["signature_rank"]),
                "y": float(line["auc_median"]),
                "n_repeats": int(line["n_repeats"]),
                "s2b_rows": r["s2b_rows"],
                "auc_min": line["auc_min"],
                "auc_max": line["auc_max"],
            }
        )
    pred, donors, fits, influence, summary = results(joined)
    putcsv(TAB / "real_line_predictions_19.csv", pred)
    putcsv(TAB / "real_donor_errors_18.csv", donors)
    putcsv(TAB / "real_donor_deletions_18.csv", influence)
    putcsv(TAB / "real_fold_models.csv", fits)
    summary.update(
        check_time=stamp(),
        measurement_version=VERSION,
        scope="exploratory, within-study line-level in vitro single-agent parent irinotecan",
        drug_rows=sum(r["n_repeats"] for r in joined),
        n_model_fits=len(fits),
    )
    putj(AUD / "real_validation.json", summary)
    print(summary)


if __name__ == "__main__":
    if sys.argv[1:] == ["--synthetic-check"]:
        synthetic_check()
    elif len(sys.argv) == 1:
        real()
    else:
        raise SystemExit(
            "Use no arguments for the scoped analysis, or --synthetic-check for the archived synthetic example."
        )
