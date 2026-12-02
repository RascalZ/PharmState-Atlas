"""Verify the submitted S6–S9 tables against their line- and donor-level inputs."""
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import spearmanr


RELEASE = Path(__file__).resolve().parent / "initial_submission_20261202"


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=0)


def check_utrecht(book):
    df = book["S6b_predictions"]
    metrics = book["S6a_metrics"]
    weights = df["line_weight_in_donor"].to_numpy()
    observed = df["auc_median"].to_numpy()
    donors = df.groupby("donor")
    assert len(df) == df["pdo"].nunique() == 19 and len(donors) == 18
    assert set(donors.get_group("P19")["pdo"]) == {"P19a", "P19b"}
    close(donors["line_weight_in_donor"].sum(), 1)
    donor_means = donors["auc_median"].mean()
    held_out_means = (donor_means.sum() - donor_means) / (len(donor_means) - 1)
    close(df["Intercept only"], df["donor"].map(held_out_means))
    observed_mean = np.average(observed, weights=weights)
    denominator = np.average((observed - observed_mean) ** 2, weights=weights)
    for source, target in [("Intercept only", "Intercept only"), ("Cell cycle", "Cycle only"),
                           ("Signature only", "Signature only"), ("Cycle + signature", "Cycle + signature")]:
        residual = df[source].to_numpy() - observed
        mse = np.average(residual ** 2, weights=weights)
        rho = spearmanr(donor_means, donors[source].mean()).statistic
        close([np.average(abs(residual), weights=weights), np.sqrt(mse),
               1 - mse / denominator, rho], metrics[target])
    print("S6: verified four metrics for each model from 19 held-out predictions per model in 18 donors.")


def check_secondary_cohorts(book):
    units = book["S7a_units"]
    registered = book["S7b_donors"].set_index(["dataset_id", "donor_id"], verify_integrity=True)
    assert units["Culture unit"].is_unique
    eligible = units["Status"].eq("eligible_support")
    assert eligible.equals(units["Adjusted high − low"].notna())
    assert units.loc[~eligible, "Reason"].str.len().gt(0).all()
    groups = units.groupby(["Study", "Donor"])["Adjusted high − low"]
    assert set(groups.groups) == set(registered.index)
    close(groups.size(), registered["registered_units"].sort_index())
    close(groups.count(), registered["eligible_units"].sort_index())
    close(groups.mean(), registered["effect164"].sort_index())
    for study, expected in [("GSE141946", (4, 4, 3, 0.1860)), ("GSE202263", (5, 2, 2, 0.2173))]:
        rows = registered.loc[study]
        effects = rows["effect164"].dropna()
        assert (rows.registered_units.sum(), rows.eligible_units.sum(),
                len(effects), round(effects.mean(), 4)) == expected
    print("S7: verified all nine culture units, eight donor summaries and both cohort means.")


def check_krieger(book, output):
    def computed(name, keys):
        return pd.read_csv(output / name).set_index(keys, verify_integrity=True)

    associations = computed("S8_associations.csv", "endpoint")
    deletions = computed("S8_deletions.csv", ["omitted", "endpoint"])
    endpoint_names = {"proliferation_inhibition_AUC": "AUCpi", "death_AUC": "AUCd"}
    refits = book["S8d_refits"].copy()
    refits["endpoint"] = refits["endpoint"].map(endpoint_names)
    refs = refits.set_index(["omitted", "endpoint"], verify_integrity=True).sort_index()
    assert len(refs) == 24 and refs.index.equals(deletions.sort_index().index)
    close(refs["rho"], deletions.sort_index()["rho"])
    close(deletions["n_lines"], 11)
    endpoints = book["S8c_endpoints"].dropna(subset=["Lines (n)"])
    assert len(endpoints) == len(associations) == 2
    for label, n, rho, lo, hi, finite, minimum, maximum in endpoints.itertuples(index=False, name=None):
        key = {"Proliferation inhibition (AUCpi)": "AUCpi", "Cell death (AUCd)": "AUCd"}[label]
        close([n, rho, lo, hi, finite], associations.loc[key, ["n_lines", "rho", "ci_low", "ci_high", "n_finite_resamples"]])
        group = deletions.xs(key, level="endpoint")["rho"]
        close([minimum, maximum], [group.min(), group.max()])

    lines = pd.read_csv(RELEASE / "data/S8_line_counts.csv").set_index("line", verify_integrity=True)
    measurements = book["S8b_lines"].set_index("pdo", verify_integrity=True)
    assert set(lines.index) == set(measurements.index) and len(lines) == 12
    assert lines.n_eligible.sum() == 46693
    for source, target in [("n_eligible", "n_eligible"), ("n_colow", "n_colow"),
                           ("AUCpi", "proliferation_inhibition_AUC"), ("AUCd", "death_AUC")]:
        close(lines[source], measurements.loc[lines.index, target])
    close(lines.n_colow / lines.n_eligible, measurements.loc[lines.index, "fraction_colow"])

    inputs = pd.read_csv(RELEASE / "data/S9_line_summaries.csv")
    line_table = book["S9b_line_scores"]
    keys = ["line", "drug", "signature_id", "source", "method"]
    fields = ["n_cells", "n_eligible", "median", "p90", "AUCpi", "AUCd"]
    lines = inputs.set_index(keys, verify_integrity=True)[fields].sort_index()
    assert len(lines) == len(line_table) == 144
    # The workbook gives the same fields in this order, with display labels in English.
    table = line_table.set_axis(keys + fields, axis="columns").set_index(keys, verify_integrity=True).sort_index()
    assert lines.index.equals(table.index)
    close(lines, table)
    scores = computed("S9_associations.csv", ["drug", "method", "score_summary", "endpoint"])
    checked = set()
    for drug, method, summary, n, *values in book["S9a_correlations"].itertuples(index=False, name=None):
        for i, endpoint in enumerate(["AUCpi", "AUCd"]):
            key = (drug, method, {"Median": "Median", "90th percentile": "P90"}[summary], endpoint)
            assert key not in checked
            checked.add(key)
            row = scores.loc[key]
            close([n, *values[3*i:3*i+3], 20_000],
                  row[["n_lines", "rho", "ci_low", "ci_high", "n_finite_resamples"]].to_numpy(dtype=float))
    assert len(checked) == 48 and checked == set(scores.index)
    print("S8 and S9: verified two prevalence associations, 24 deletion estimates, "
          "144 line–drug–method records and 48 six-drug associations against the workbook.")


def main():
    wb = load_workbook(RELEASE / "Supplementary_Tables_S1-S9.xlsx", read_only=True, data_only=True)
    book = {}
    for title in ["S6a_metrics", "S6b_predictions", "S7a_units", "S7b_donors",
                  "S8b_lines", "S8c_endpoints", "S8d_refits", "S9a_correlations", "S9b_line_scores"]:
        rows = wb[title].iter_rows(min_row=3, values_only=True)
        columns = next(rows)
        book[title] = pd.DataFrame(rows, columns=columns)
    wb.close()
    check_utrecht(book)
    check_secondary_cohorts(book)
    with TemporaryDirectory() as target:
        subprocess.run([sys.executable, str(RELEASE / "reproduce_tables.py"), "--output", target], check=True)
        check_krieger(book, Path(target))


if __name__ == "__main__":
    main()
