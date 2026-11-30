"""Run the preregistered simulations. No study expression or assay inputs."""

import argparse
import csv
import gzip
import io
import json
import math
from datetime import datetime, timezone, timedelta
from pathlib import Path
import sys
import numpy as np
import scipy
from design import ROOT, TABLES, AUDIT, Folds, evaluate, latent_batch, protocol


def project_access_guard():
    project = ROOT.parents[2]
    runtime = Path(sys.prefix).resolve()
    read_paths = set()

    def guard(event, args):
        if event != "open" or not isinstance(args[0], (str, Path)):
            return
        path = Path(args[0]).resolve()
        if not path.is_relative_to(project):
            return
        if path.is_relative_to(ROOT):
            if isinstance(args[1], str) and "r" in args[1]:
                read_paths.add(path.relative_to(ROOT).as_posix())
        elif not path.is_relative_to(runtime):
            raise PermissionError(
                "Simulation attempted to access a non-task project file: " + str(path)
            )

    sys.addaudithook(guard)
    return read_paths


def write_table(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, obj):
    path.write_text(
        json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )


def probability_row(label, name, k, n):
    if n == 0:
        return dict(
            **label,
            event=name,
            k=0,
            n=0,
            probability="",
            mcse="",
            wilson95_low="",
            wilson95_high="",
        )
    p = k / n
    z = 1.959963984540054
    denominator = 1 + z * z / n
    center = (p + z * z / (2 * n)) / denominator
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denominator
    return dict(
        **label,
        event=name,
        k=k,
        n=n,
        probability=p,
        mcse=math.sqrt(p * (1 - p) / n),
        wilson95_low=max(0, center - half),
        wilson95_high=min(1, center + half),
    )


def q(x, probability):
    return float(np.quantile(x, probability)) if len(x) else float("nan")


def mean(x):
    return float(np.mean(x)) if len(x) else float("nan")


def summarize(label, data):
    total = len(data["delta"])
    good = np.isfinite(data["delta"])
    complete = (
        good & (data["n_failed_deletion_pairs"] == 0) & np.isfinite(data["max_change"])
    )
    d, risk = data["delta"], data["same_fits_new_donor_delta"]
    lo, hi = data["deletion_min"], data["deletion_max"]
    pos = good & (d > 0)
    neg = good & (d < 0)
    turns = complete & ((pos & (lo < 0)) | (neg & (hi > 0)))
    positive_jack = complete & pos
    loses_positive = positive_jack & (lo <= 0)
    stable_positive = positive_jack & (lo > 0)
    mask_risk = good & np.isfinite(risk)
    discrepancy = (d - risk)[mask_risk]
    neval, ncomp = int(good.sum()), int(complete.sum())
    beta, rho = label["beta_signature"], label["rho"]
    unique_variance = beta**2 * (1 - rho**2)
    # The frozen conditional residual SD is 1. This reference knows the coefficients.
    ideal = math.sqrt(2 / math.pi) * math.expm1(0.5 * math.log1p(unique_variance))
    delta = d[good]
    sd = float(np.std(delta, ddof=1)) if neval > 1 else float("nan")
    counts = dict(
        n_planned=total, n_primary_evaluable=neval, n_deletion_evaluable=ncomp
    )
    summary = dict(
        **label,
        **counts,
        partial_r2=unique_variance / (1 + unique_variance),
        population_known_coefficient_gain=ideal,
        mean_mae_cycle=mean(data["mae_cycle"][good]),
        mean_mae_cycle_signature=mean(data["mae_cycle_signature"][good]),
        delta_mean=mean(delta),
        delta_mean_mcse=sd / math.sqrt(neval) if neval else float("nan"),
        delta_median=q(delta, 0.5),
        delta_sd=sd,
        delta_q025=q(delta, 0.025),
        delta_q975=q(delta, 0.975),
        n_positive=int(pos.sum()),
        n_negative=int(neg.sum()),
        n_exact_zero=int(np.sum(good & (d == 0))),
        p_positive=pos.sum() / total,
    )
    lev = data["max_change"][complete]
    influence = dict(
        **label,
        **counts,
        median_max_abs_change=q(lev, 0.5),
        p95_max_abs_change=q(lev, 0.95),
        any_strict_flip=int(turns.sum()),
        p_any_strict_flip=turns.sum() / total,
        positive_with_deletion_results=int(positive_jack.sum()),
        positive_lost_on_deletion=int(loses_positive.sum()),
        p_lose_positive_given_positive=(
            loses_positive.sum() / positive_jack.sum()
            if positive_jack.any()
            else float("nan")
        ),
        positive_after_every_deletion=int(stable_positive.sum()),
        two_line_donor_most_influential=int(
            data["most_influential_has_two"][complete].sum()
        ),
    )
    precision = dict(
        **label,
        **counts,
        mean_expected_gain_same_fits=mean(risk[mask_risk]),
        median_expected_gain_same_fits=q(risk[mask_risk], 0.5),
        mean_CV_minus_expected=mean(discrepancy),
        mcse_mean_discrepancy=(
            float(discrepancy.std(ddof=1)) / math.sqrt(len(discrepancy))
            if len(discrepancy) > 1
            else float("nan")
        ),
        rmse_CV_minus_expected=math.sqrt(mean(discrepancy**2)),
        discrepancy_q025=q(discrepancy, 0.025),
        discrepancy_q975=q(discrepancy, 0.975),
        p_opposite_sign_CV_and_expected=np.sum(mask_risk & (d * risk < 0)) / total,
    )
    events = [
        ("CV_positive", pos, total),
        ("any_strict_sign_reversal_after_deleting_one", turns, total),
        ("CV_positive_and_positive_after_every_deletion", stable_positive, total),
        (
            "loses_positive_after_deletion_given_positive_and_evaluable",
            loses_positive,
            int(positive_jack.sum()),
        ),
        (
            "two_line_donor_has_maximum_influence_given_evaluable",
            complete & (data["most_influential_has_two"] == 1),
            ncomp,
        ),
        (
            "CV_and_same_fits_expected_gain_have_opposite_sign",
            mask_risk & (d * risk < 0),
            total,
        ),
    ]
    probs = [probability_row(label, name, int(e.sum()), den) for name, e, den in events]
    return summary, influence, precision, probs


def export_example(cfg):
    n, rho, beta = 18, 0.6, 0.35
    f = Folds.make(cfg, n)
    m, d = evaluate(latent_batch(cfg, [1]), f, rho, beta, cfg, details=True)
    rows = []
    for i in range(n):
        k = 2 if f.double[i] else 1
        for j in range(k):
            c, s, y = (float(d[v][0, i, j]) for v in ("c", "s", "y"))

            def pred(fit):
                return (
                    fit.intercept[0, i] + fit.cycle[0, i] * c + fit.signature[0, i] * s
                )

            p0, p1 = pred(d["base"]), pred(d["full"])
            rows.append(
                dict(
                    replicate=1,
                    n_donors=n,
                    rho=rho,
                    beta_signature=beta,
                    donor=f"SIM{i + 1:02}",
                    culture=f"SIM{i + 1:02}_{j + 1}",
                    cultures_from_donor=k,
                    training_donors=n - 1,
                    training_cultures=n + int(f.double.sum()) - k,
                    line_weight_in_donor=1 / k,
                    cycle=c,
                    signature=s,
                    synthetic_outcome=y,
                    prediction_cycle=p0,
                    prediction_cycle_signature=p1,
                    abs_error_cycle=abs(y - p0),
                    abs_error_cycle_signature=abs(y - p1),
                    donor_delta=d["base_losses"][0, i] - d["full_losses"][0, i],
                )
            )
    write_table(TABLES / "example_19_synthetic_lines.csv", rows)
    rows = [
        dict(
            replicate=1,
            deleted_donor=f"SIM{i + 1:02}",
            deleted_lines=1 + int(f.double[i]),
            donors_remaining=n - 1,
            donors_per_training_fold=n - 2,
            all_donor_delta=m["delta"][0],
            delta_after_full_revalidation=d["delete_delta"][0, i],
            signed_change=d["delete_delta"][0, i] - m["delta"][0],
        )
        for i in range(n)
    ]
    write_table(TABLES / "example_18_deletions.csv", rows)


def compact_comparison(summary, influence):
    result = {(r["n_donors"], r["rho"], r["beta_signature"]): r for r in summary}
    sensitivity = {(r["n_donors"], r["rho"], r["beta_signature"]): r for r in influence}
    rows = []
    for beta, rho in sorted({(b, r) for _, r, b in result if b != 0 or r == 0}):
        row = {
            "相关系数": "0、0.6、0.9" if beta == 0 else rho,
            "假定签名系数": beta,
            "假定解释的剩余方差百分比": round(
                100 * result[18, rho, beta]["partial_r2"], 2
            ),
        }
        for n in (18, 36):
            s = result[n, rho, beta]
            i = sensitivity[n, rho, beta]
            prefix = f"{n}人"
            row[prefix + "误差差均值"] = round(s["delta_mean"], 4)
            row[prefix + "跨模拟95%范围"] = (
                f"[{s['delta_q025']:.4f}, {s['delta_q975']:.4f}]"
            )
            row[prefix + "正差次数/全部"] = f"{s['n_positive']}/{s['n_planned']}"
            row[prefix + "删一失去正向次数/原本正向"] = (
                f"{i['positive_lost_on_deletion']}/{i['positive_with_deletion_results']}"
            )
        rows.append(row)
    write_table(TABLES / "简明对照.csv", rows)


def save_outputs(cfg, all_metrics, folds):
    summaries, influences, precisions, probabilities = [], [], [], []
    path = TABLES / "replicate_metrics.csv.gz"
    with (
        path.open("wb") as file,
        gzip.GzipFile(
            filename="", mode="wb", compresslevel=6, mtime=0, fileobj=file
        ) as gz,
        io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream,
    ):
        writer = csv.writer(stream, lineterminator="\n")
        first = True
        for (n, rho, beta), data in all_metrics.items():
            label = dict(
                n_donors=n,
                n_cultures=n + int(folds[n].double.sum()),
                rho=rho,
                beta_signature=beta,
            )
            if first:
                writer.writerow([*label, "replicate", *data])
                first = False
            writer.writerows(
                [*label.values(), i, *row]
                for i, row in enumerate(zip(*data.values()), 1)
            )
            s, li, pr, ps = summarize(label, data)
            summaries.append(s)
            influences.append(li)
            precisions.append(pr)
            probabilities.extend(ps)
    for name, rows in [
        ("scenario_summary", summaries),
        ("donor_influence", influences),
        ("prediction_precision", precisions),
        ("monte_carlo_probabilities", probabilities),
    ]:
        write_table(TABLES / (name + ".csv"), rows)
    compact_comparison(summaries, influences)
    export_example(cfg)


def run(batch_size):
    if batch_size < 1:
        raise ValueError("batch size must be positive")
    access = project_access_guard()
    cfg = protocol()
    TABLES.mkdir(exist_ok=True)
    AUDIT.mkdir(exist_ok=True)
    folds = {n: Folds.make(cfg, n) for n in cfg["donor_counts"]}
    r = cfg["replicates"]
    all_metrics = {}
    for start in range(0, r, batch_size):
        end = min(r, start + batch_size)
        latent = latent_batch(cfg, range(start + 1, end + 1))
        for n, f in folds.items():
            for rho in cfg["correlations"]:
                for beta in cfg["signature_coefficients"]:
                    key = (n, rho, beta)
                    m = evaluate(latent, f, rho, beta, cfg)
                    if key not in all_metrics:
                        all_metrics[key] = {
                            k: np.empty(r, dtype=v.dtype) for k, v in m.items()
                        }
                    for metric, v in m.items():
                        all_metrics[key][metric][start:end] = v
        if start // batch_size % 20 == 0 or end == r:
            print(f"Independent iterations {end}/{r}", flush=True)
    save_outputs(cfg, all_metrics, folds)
    report = dict(
        at=datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        category="synthetic design simulation",
        protocol_sha256=(ROOT / "protocol.sha256").read_text().strip(),
        root_seed=cfg["root_seed"],
        n_independent_iterations=r,
        scenario_count=len(all_metrics),
        scenario_iterations=r * len(all_metrics),
        batch_size=batch_size,
        failed_primary_fit_count=sum(
            int(d["n_failed_primary"].sum()) for d in all_metrics.values()
        ),
        failed_delete_pair_fit_count=sum(
            int(d["n_failed_deletion_pairs"].sum()) for d in all_metrics.values()
        ),
        python=sys.version.split()[0],
        numpy=np.__version__,
        scipy=scipy.__version__,
        project_input_files_seen_after_guard=sorted(access),
        real_measurement_files_used=0,
    )
    write_json(AUDIT / "run.json", report)
    print(json.dumps(report, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-size", type=int, default=64)
    run(parser.parse_args().batch_size)
