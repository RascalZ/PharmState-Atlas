"""Independently check simulated folds by refitting row-by-row weighted regressions."""

import csv
import gzip
import math
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm
from design import AUDIT, TABLES, Folds, evaluate, latent_batch, protocol
from simulate import project_access_guard, write_json


def source_table(name):
    with (TABLES / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def direct_fit(x, y, w, wanted):
    train = x[:, wanted]
    mu = np.average(train, axis=0, weights=w)
    sd = np.sqrt(np.average((train - mu) ** 2, axis=0, weights=w))
    design = np.column_stack([np.ones(len(train)), (train - mu) / sd])
    root_w = np.sqrt(w)
    b, _, rank, _ = np.linalg.lstsq(design * root_w[:, None], y * root_w, rcond=None)
    assert rank == design.shape[1]
    slopes = b[1:] / sd
    raw = np.zeros(3)
    raw[0] = b[0] - mu @ slopes
    raw[np.array(wanted) + 1] = slopes
    return raw


def reference_cv(x, y, ids, cfg, excluded=0):
    retained = np.unique(ids[ids != excluded])
    out = np.zeros((len(retained), 2))
    coefficients = []
    for k, held in enumerate(retained):
        train = (ids != held) & (ids != excluded)
        test = ids == held
        assert not set(ids[test]) & set(ids[train])
        assert set(ids[train]) == set(retained) - {held}
        counts = np.bincount(ids[train], minlength=max(ids) + 1)
        w = 1 / counts[ids[train]]
        by_id = np.bincount(ids[train], weights=w, minlength=max(ids) + 1)
        assert np.allclose(by_id[by_id > 0], 1) and np.isclose(
            w.sum(), len(retained) - 1
        )
        coef = [direct_fit(x[train], y[train], w, cols) for cols in ([0], [0, 1])]
        test_design = np.column_stack([np.ones(test.sum()), x[test]])
        for j, b in enumerate(coef):
            out[k, j] = np.abs(y[test] - test_design @ b).mean()
        coefficients.append(coef)
    return out, np.array(coefficients)


def quadrature_risk(coef, rho, beta, cfg):
    gap = np.array([cfg["cycle_coefficient"], beta]) - coef[1:]
    covariance = np.array([[1, rho], [rho, 1]])
    sd = math.sqrt(cfg["residual_sd"] ** 2 + gap @ covariance @ gap)
    mu = -coef[0]
    # Integrate over the fresh donor's scalar Gaussian prediction error.
    return (
        quad(lambda z: -z * norm.pdf(z, mu, sd), -np.inf, 0)[0]
        + quad(lambda z: z * norm.pdf(z, mu, sd), 0, np.inf)[0]
    )


def main():
    project_access_guard()
    cfg = protocol()
    largest = dict(
        donor_loss=0.0, delete_delta=0.0, fit_coefficient=0.0, risk_integral=0.0
    )
    n_checked = 0
    for rep in [1, 17]:
        latent = latent_batch(cfg, [rep])
        for n in [18, 36]:
            f = Folds.make(cfg, n)
            ids = np.repeat(np.arange(1, n + 1), 1 + f.double.astype(int))
            slot = np.array([j for d in range(n) for j in range(1 + int(f.double[d]))])
            assert len(ids) == {18: 19, 36: 38}[n]
            for rho, beta in [(0.9, 0.0), (0.6, 0.35), (0.0, 0.7), (0.9, 0.7)]:
                values, details = evaluate(latent, f, rho, beta, cfg, details=True)
                # Form C,S,Y from the protocol again, without the main runner's fold formula.
                c = latent[0, ids - 1, slot, 0]
                z = latent[0, ids - 1, slot, 1]
                e = latent[0, ids - 1, slot, 2]
                s = rho * c + np.sqrt(1 - rho * rho) * z
                x = np.column_stack([c, s])
                y = cfg["cycle_coefficient"] * c + beta * s + cfg["residual_sd"] * e
                loss, coef = reference_cv(x, y, ids, cfg)
                delta = np.mean(loss[:, 0] - loss[:, 1])
                assert np.isclose(delta, values["delta"][0], rtol=0, atol=1e-11)
                for m, k in [("base_losses", 0), ("full_losses", 1)]:
                    largest["donor_loss"] = max(
                        largest["donor_loss"],
                        np.max(np.abs(loss[:, k] - details[m][0])),
                    )
                for method, k in [("base", 0), ("full", 1)]:
                    fit = details[method]
                    candidate = np.column_stack(
                        [fit.intercept[0], fit.cycle[0], fit.signature[0]]
                    )
                    largest["fit_coefficient"] = max(
                        largest["fit_coefficient"],
                        np.max(np.abs(candidate - coef[:, k])),
                    )
                for deleted in range(1, n + 1):
                    reduced, _ = reference_cv(x, y, ids, cfg, excluded=deleted)
                    ref = np.mean(reduced[:, 0] - reduced[:, 1])
                    largest["delete_delta"] = max(
                        largest["delete_delta"],
                        abs(ref - details["delete_delta"][0, deleted - 1]),
                    )
                n_checked += n * n
                if rep == 1 and n == 18 and rho == 0.6:
                    gains = [
                        quadrature_risk(b[0], rho, beta, cfg)
                        - quadrature_risk(b[1], rho, beta, cfg)
                        for b in coef
                    ]
                    largest["risk_integral"] = abs(
                        float(np.mean(gains)) - values["same_fits_new_donor_delta"][0]
                    )
    assert max(largest.values()) < 5e-10, largest

    # Under the null, S spans exactly the same space with C at every rho.
    delta_null = {}
    counts = {}
    with gzip.open(
        TABLES / "replicate_metrics.csv.gz", "rt", encoding="utf-8", newline=""
    ) as stream:
        for row in csv.DictReader(stream):
            n, rep = int(row["n_donors"]), int(row["replicate"])
            rho, beta = float(row["rho"]), float(row["beta_signature"])
            counts[n, rho, beta] = counts.get((n, rho, beta), 0) + 1
            if beta == 0:
                delta_null.setdefault((n, rep), []).append(float(row["delta"]))
    max_null_deviation = max(max(v) - min(v) for v in delta_null.values())
    assert len(counts) == 18 and all(v == cfg["replicates"] for v in counts.values())
    assert len(delta_null) == 2 * cfg["replicates"] and max_null_deviation < 2e-12
    ex = source_table("example_19_synthetic_lines.csv")
    donors = set(r["donor"] for r in ex)

    def d_mean(rows):
        return np.mean(
            [
                float(r["abs_error_cycle"]) - float(r["abs_error_cycle_signature"])
                for r in rows
            ]
        )

    example_delta = np.mean(
        [d_mean([r for r in ex if r["donor"] == donor]) for donor in sorted(donors)]
    )
    ex_delete = source_table("example_18_deletions.csv")
    assert len(ex) == 19 and len(donors) == 18 and len(ex_delete) == 18
    assert abs(example_delta - float(ex_delete[0]["all_donor_delta"])) < 1e-12
    # Explicit failure case: a perfectly collinear synthetic design cannot identify two slopes.
    f = Folds.make(cfg, 18)
    fake = latent_batch(cfg, [99])
    fake[:, :, :, 1] = fake[:, :, :, 0]
    v = evaluate(fake, f, 0, 0.35, cfg)
    assert v["n_failed_primary"][0] == 18 and not np.isfinite(v["delta"][0])
    precisions = source_table("prediction_precision.csv")
    zmax = max(
        abs(float(r["mean_CV_minus_expected"]) / float(r["mcse_mean_discrepancy"]))
        for r in precisions
    )
    write_json(
        AUDIT / "verification.json",
        dict(
            status="PASS_synthetic_implementation_only",
            n_reference_holdout_and_deletion_folds=n_checked,
            reference_replicates=[1, 17],
            max_absolute_difference=largest,
            null_invariance_max_difference=max_null_deviation,
            max_abs_simulation_mean_discrepancy_in_MCSE=zmax,
            expected_exact_collinearity_failure_checked=True,
            example_delta_from_19_synthetic_lines=float(example_delta),
            scenario_replicates=sum(counts.values()),
        ),
    )
    print(
        "Independent least-squares folds checked:",
        n_checked,
        "maximum absolute difference:",
        float(max(largest.values())),
    )


if __name__ == "__main__":
    main()
