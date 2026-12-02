"""Reproduce the Krieger line-level results in Supplementary Tables S8 and S9."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr


HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
N_BOOTSTRAP = 20_000


def read(name):
    return pd.read_csv(DATA / name, float_precision="round_trip")


def donor_draws(n, seed):
    return np.random.default_rng(seed).integers(0, n, size=(N_BOOTSTRAP, n))


def correlation_interval(score, outcome, draws):
    x = np.asarray(score, dtype=float)
    y = np.asarray(outcome, dtype=float)
    assert x.shape == y.shape == (draws.shape[1],)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    rx = rankdata(x[draws], axis=1, method="average")
    ry = rankdata(y[draws], axis=1, method="average")
    rx -= rx.mean(axis=1, keepdims=True)
    ry -= ry.mean(axis=1, keepdims=True)
    denom = np.sqrt((rx * rx).sum(axis=1) * (ry * ry).sum(axis=1))
    values = np.divide((rx * ry).sum(axis=1), denom, out=np.full(len(denom), np.nan),
                       where=denom > 0)
    lo, hi = np.nanquantile(values, [0.025, 0.975])
    return dict(rho=spearmanr(x, y).statistic, ci_low=lo, ci_high=hi,
                n_finite_resamples=int(np.isfinite(values).sum()))


def table_s8(output):
    lines = read("S8_line_counts.csv").set_index("line", verify_integrity=True).sort_index()
    deleted = read("S8_line_counts_after_deletion.csv")
    archived = read("S8_deletion_estimates.csv").set_index(["omitted", "endpoint"], verify_integrity=True)
    assert len(lines) == 12 and len(archived) == 24 and len(deleted) == 132
    assert set(deleted.omitted) == set(lines.index)
    assert (lines.n_colow.between(0, lines.n_eligible)).all()
    draws = donor_draws(len(lines), 20261202)
    full = []
    deletion_estimates = []
    for endpoint in ["AUCpi", "AUCd"]:
        fractions = lines.n_colow / lines.n_eligible
        full.append(dict(endpoint=endpoint, n_lines=len(lines),
                         **correlation_interval(fractions, lines[endpoint], draws)))
        for omitted, group in deleted.groupby("omitted"):
            group = group.set_index("line", verify_integrity=True).sort_index()
            assert set(group.index) == set(lines.index) - {omitted}
            assert group.n_eligible.eq(lines.loc[group.index, "n_eligible"]).all()
            assert group.n_colow.between(0, group.n_eligible).all()
            rho = spearmanr(group.n_colow / group.n_eligible,
                            lines.loc[group.index, endpoint]).statistic
            np.testing.assert_allclose(rho, archived.loc[(omitted, endpoint), "rho"], atol=1e-12, rtol=0)
            deletion_estimates.append(dict(omitted=omitted, endpoint=endpoint, n_lines=len(group), rho=rho))
    pd.DataFrame(full).to_csv(output / "S8_associations.csv", index=False)
    pd.DataFrame(deletion_estimates).to_csv(output / "S8_deletions.csv", index=False)


def table_s9(output):
    scores = read("S9_line_summaries.csv")
    line_ids = sorted(scores.line.unique())
    assert len(scores) == 144 and len(line_ids) == 12
    assert scores.drug.nunique() == 6 and scores.method.nunique() == 2
    draws = donor_draws(len(line_ids), 20261106)
    rows = []
    for (drug, sid, source, method), group in scores.groupby(["drug", "signature_id", "source", "method"]):
        group = group.set_index("line", verify_integrity=True).sort_index()
        assert list(group.index) == line_ids
        for summary, column in [("Median", "median"), ("P90", "p90")]:
            for endpoint in ["AUCpi", "AUCd"]:
                result = correlation_interval(group[column], group[endpoint], draws)
                rows.append(dict(drug=drug, signature_id=sid, source=source, method=method,
                                 score_summary=summary, endpoint=endpoint, n_lines=len(group), **result))
    assert len(rows) == 48
    pd.DataFrame(rows).to_csv(output / "S9_associations.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "results")
    destination = parser.parse_args().output
    destination.mkdir(parents=True, exist_ok=True)
    table_s8(destination)
    table_s9(destination)
    print("Reproduced two full-cohort S8 estimates and 48 S9 estimates with intervals.")
    print("Verified all 24 S8 deletion estimates from retained-line counts.")
