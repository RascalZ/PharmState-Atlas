"""Synthetic donor data and grouped cross-validation for the frozen protocol."""

from dataclasses import dataclass
from pathlib import Path
import hashlib
import json
import numpy as np
from scipy.special import erf

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "tables"
AUDIT = ROOT / "audit"


def protocol():
    path = ROOT / "protocol.json"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != (ROOT / "protocol.sha256").read_text().strip():
        raise ValueError("Frozen protocol checksum differs")
    return json.loads(path.read_text(encoding="utf-8"))


def latent_batch(cfg, replicate_ids):
    """Draw the same latent population across scenarios within an iteration."""
    n = max(cfg["donor_counts"])
    icc = np.array([cfg["predictor_icc"], cfg["predictor_icc"], cfg["residual_icc"]])
    values = np.empty((len(replicate_ids), n, 2, 3))
    for k, replicate in enumerate(replicate_ids):
        seed = np.random.SeedSequence([cfg["root_seed"], int(replicate)])
        rng = np.random.Generator(np.random.PCG64(seed))
        donor = rng.standard_normal((n, 1, 3))
        line = rng.standard_normal((n, 2, 3))
        values[k] = np.sqrt(icc) * donor + np.sqrt(1 - icc) * line
    return values


@dataclass
class Folds:
    n: int
    double: np.ndarray
    first: np.ndarray
    second: np.ndarray
    train_n: np.ndarray

    @classmethod
    def make(cls, cfg, n):
        double = np.isin(np.arange(1, n + 1), cfg["double_culture_donors_one_based"])
        a, b = np.triu_indices(n, 1)
        # Singles give the ordinary donor-held-out validation. Each unordered pair
        # supplies both directions of the complete recalculation after deleting one donor.
        first = np.concatenate((np.arange(n), a))
        counts = np.concatenate((np.full(n, n - 1), np.full(len(a), n - 2)))
        return cls(n, double, first, b, counts)

    def mean_in_train(self, values):
        by_donor = values[:, :, 0].copy()
        by_donor[:, self.double] = values[:, self.double, :].mean(axis=2)
        total = by_donor.sum(axis=1, keepdims=True)
        keep = total - by_donor[:, self.first]
        keep[:, self.n :] -= by_donor[:, self.second]
        return keep / self.train_n


@dataclass
class Fit:
    intercept: np.ndarray
    cycle: np.ndarray
    signature: np.ndarray

    def take(self, indices):
        return Fit(
            self.intercept[:, indices],
            self.cycle[:, indices],
            self.signature[:, indices],
        )

    def predict(self, c, s):
        return self.intercept + self.cycle * c + self.signature * s


def fit_training_sets(c, s, y, folds):
    """Solve weighted least squares in training-standardized coordinates for each fold."""
    mean = folds.mean_in_train
    mc, ms, my = mean(c), mean(s), mean(y)
    vc, vs = mean(c * c) - mc * mc, mean(s * s) - ms * ms
    tol = 64 * np.finfo(float).eps
    with np.errstate(invalid="ignore", divide="ignore"):
        sc, ss = np.sqrt(vc), np.sqrt(vs)
        correlation = (mean(c * s) - mc * ms) / (sc * ss)
        cy = (mean(c * y) - mc * my) / sc
        sy = (mean(s * y) - ms * my) / ss
        determinant = 1 - correlation**2
        valid = (vc > 0) & (vs > 0) & (determinant > tol)
        base_c = cy / sc
        standard_s = (sy - correlation * cy) / determinant
        full_s = np.where(valid, standard_s / ss, np.nan)
        full_c = np.where(valid, (cy - correlation * standard_s) / sc, np.nan)
    base = Fit(my - base_c * mc, base_c, np.zeros_like(base_c))
    full = Fit(my - full_c * mc - full_s * ms, full_c, full_s)
    return base, full, valid


def held_loss(fit, c, s, y, donors, double):
    first_error = np.abs(
        y[:, donors, 0] - fit.predict(c[:, donors, 0], s[:, donors, 0])
    )
    second_error = np.abs(
        y[:, donors, 1] - fit.predict(c[:, donors, 1], s[:, donors, 1])
    )
    return np.where(double[donors], (first_error + second_error) / 2, first_error)


def expected_mae(fit, rho, beta_c, beta_s, noise_sd):
    """E|Y-new_prediction| for each fitted model on an independent Gaussian line.

    Sibling lines have the same marginal expectation, so this also gives the
    expectation of the new donor's within-donor mean absolute loss.
    """
    dc, ds = beta_c - fit.cycle, beta_s - fit.signature
    sd = np.sqrt(noise_sd**2 + dc**2 + ds**2 + 2 * rho * dc * ds)
    mu = -fit.intercept
    standardized = mu / sd
    return sd * np.sqrt(2 / np.pi) * np.exp(-(standardized**2) / 2) + mu * erf(
        standardized / np.sqrt(2)
    )


def observed(latent, folds, rho, beta, cfg):
    arr = latent[:, : folds.n]
    c, z, e = arr[..., 0], arr[..., 1], arr[..., 2]
    s = rho * c + np.sqrt(1 - rho**2) * z
    y = cfg["cycle_coefficient"] * c + beta * s + cfg["residual_sd"] * e
    return c, s, y


def evaluate(latent, folds, rho, beta, cfg, details=False):
    n = folds.n
    c, s, y = observed(latent, folds, rho, beta, cfg)
    base, full, valid = fit_training_sets(c, s, y, folds)
    first0 = held_loss(base, c, s, y, folds.first, folds.double)
    first1 = held_loss(full, c, s, y, folds.first, folds.double)
    donor_diff = (first0 - first1)[:, :n]
    base_mae, full_mae = first0[:, :n].mean(axis=1), first1[:, :n].mean(axis=1)
    delta = donor_diff.mean(axis=1)

    # Matrix row is the discarded donor; column is the donor being predicted.
    pairs = slice(n, None)
    first_pair = folds.first[pairs]
    second0 = held_loss(base.take(pairs), c, s, y, folds.second, folds.double)
    second1 = held_loss(full.take(pairs), c, s, y, folds.second, folds.double)
    deleted_held = np.zeros((len(c), n, n), dtype=float)
    deleted_held[:, folds.second, first_pair] = (first0 - first1)[:, n:]
    deleted_held[:, first_pair, folds.second] = second0 - second1
    delete_delta = deleted_held.sum(axis=2) / (n - 1)
    change = np.abs(delete_delta - delta[:, None])
    max_change = change.max(axis=1)
    max_donor = change.argmax(axis=1)
    fail_main = np.sum(~valid[:, :n], axis=1)
    fail_pair = np.sum(~valid[:, n:], axis=1)
    all_valid = (fail_main == 0) & (fail_pair == 0)
    primary_base, primary_full = base.take(slice(n)), full.take(slice(n))
    risk0 = expected_mae(
        primary_base, rho, cfg["cycle_coefficient"], beta, cfg["residual_sd"]
    )
    risk1 = expected_mae(
        primary_full, rho, cfg["cycle_coefficient"], beta, cfg["residual_sd"]
    )
    risk_delta = (risk0 - risk1).mean(axis=1)
    metrics = dict(
        mae_cycle=base_mae,
        mae_cycle_signature=full_mae,
        delta=delta,
        same_fits_new_donor_delta=risk_delta,
        deletion_min=delete_delta.min(axis=1),
        deletion_max=delete_delta.max(axis=1),
        max_change=max_change,
        most_influential_donor=np.where(all_valid, max_donor + 1, 0),
        most_influential_has_two=np.where(all_valid, folds.double[max_donor], 0),
        n_failed_primary=fail_main,
        n_failed_deletion_pairs=fail_pair,
    )
    if details:
        return metrics, dict(
            c=c,
            s=s,
            y=y,
            base=primary_base,
            full=primary_full,
            base_losses=first0[:, :n],
            full_losses=first1[:, :n],
            delete_delta=delete_delta,
        )
    return metrics
