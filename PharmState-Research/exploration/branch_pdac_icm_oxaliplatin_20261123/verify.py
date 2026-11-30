"""Audit table arithmetic and independently reconstruct one PDO from its native UMI files."""
import gc
import gzip

from run import (BRANCH, CHECKS, INPUTS, OLD, OX, PROTOCOL, REPAIR, TABLES, control_sources,
                 jread, jwrite, metadata, now, read, resources, sha, signature)
import numpy as np
import pandas as pd
import psutil
from scipy import __version__ as scipy_version
from scipy.io import mmread
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits


MAIN = "DMSO_reference"
LOCAL = "own_arm_q25"
SHARED = "DMSO_reference_common_range"
METHODS = ("ucell_signed", "bcs")
PROGRAMS = ("EMT_program", "hypoxia_program", "apoptosis_program_158", "cycle_program")
SCORES = ("EMT", "hypoxia", "apoptosis158", "cycle312")
COLUMNS = ["high_events", "high_n", "low_events", "low_n"]
Q = ["q25_EMT", "q25_hypoxia", "q25_apoptosis"]


def type7(values, p):
    ordered = np.sort(values)
    rank = (len(ordered) - 1) * p
    left = int(rank)
    weight = rank - left
    return ordered[left] if weight == 0 else (1-weight)*ordered[left] + weight*ordered[left+1]


def explicit_support(frame, label):
    valid = np.isfinite(frame[[*SCORES, "depth"]].to_numpy()).all(axis=1)
    high = valid & (label == "pred_S")
    low = valid & (label == "pred_R")
    keep = high | low
    for key in ["depth", "cycle312"]:
        values = frame[key].to_numpy()
        lower = max(type7(values[high], .05), type7(values[low], .05))
        upper = min(type7(values[high], .95), type7(values[low], .95))
        keep &= (values >= lower) & (values <= upper)
    return keep


def group_label(values):
    finite = np.isfinite(values)
    low, high = [type7(values[finite], p) for p in (.25,.75)]
    return np.select([~finite, values < low, values > high, (values == low)|(values == high)],
                     ["not_scored", "pred_R", "pred_S", "boundary_tie"], default="middle")


def raw_case(files, scored):
    axis = pd.read_csv(files["features"], sep="\t", header=None, dtype=str)[1]
    with gzip.open(files["barcodes"], "rt", encoding="utf-8") as f:
        barcodes = f.read().splitlines()
    with gzip.open(files["matrix"], "rb") as f, threadpool_limits(limits=1):
        counts = mmread(f).tocsc()
    counts.sort_indices()
    assert counts.shape == (len(axis), len(barcodes)) and barcodes == scored.cell_id.tolist()
    total = np.asarray(counts.sum(axis=0, dtype=np.int64)).ravel()
    np.testing.assert_array_equal(total, scored.n_counts)
    lookup = {g: i for i, g in axis[~axis.duplicated(keep=False)].items()}
    genes = jread(INPUTS / "colow_programs.json")
    frame = pd.DataFrame({"cell_id": barcodes, "depth": np.log1p(total)})
    max_abs = {}
    for program, name in zip(PROGRAMS, SCORES):
        wanted = [lookup[g] for g in genes[program]]
        expression = counts[wanted, :].toarray()
        score = np.log1p(expression * 10000 / total).mean(axis=0)
        frame[name] = score
        archived = scored[program if program.endswith("_158") else program + "__common_raw4"]
        max_abs[name] = float(np.max(np.abs(archived - score)))
        np.testing.assert_allclose(score, archived, rtol=0, atol=1e-12)

    sig = signature()
    wanted = [np.array([lookup[g] for g in sig[side] if g in lookup]) for side in ("up", "down")]
    detection = np.zeros(len(total), dtype=np.int32)
    bc = []
    for rows in wanted:
        sub = counts[rows, :].toarray()
        detection += np.count_nonzero(sub, axis=0)
        expr = np.log1p(sub * (10000 / total))
        avg = np.mean(expr, axis=0)
        std = np.std(expr, axis=0, ddof=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            bc.append(np.nan_to_num(avg * (np.sum(expr, axis=0) - std) / (avg + std), nan=0.0))
    eligible = detection >= 50
    raw_bcs = np.where(eligible, np.round(bc[0] - bc[1], 2), np.nan)

    # All zeros tie at a rank > 1500 for this axis. Rank the stored positives only.
    assert counts.shape[0] > 3000
    signed = np.full(len(total), np.nan)
    for col in np.flatnonzero(eligible):
        start, end = counts.indptr[col:col+2]
        pos = counts.indices[start:end]
        rankings = np.minimum(rankdata(-counts.data[start:end], method="average"), 1500)
        values = []
        for rows in wanted:
            hit = np.searchsorted(pos, rows)
            has_count = pos[np.minimum(hit, len(pos)-1)] == rows
            ns = len(rows)
            u = rankings[hit[has_count]].sum() + 1500 * (ns - sum(has_count))
            value = 1 - (u - ns*(ns+1)/2)/(1500*ns - ns*(ns+1)/2)
            values.append(float(format(value, ".15g")))
        signed[col] = values[0] - values[1]

    for method, values in zip(METHODS, (signed, raw_bcs)):
        expected = scored[OX + "__" + method + "__score"].to_numpy()
        np.testing.assert_array_equal(np.isnan(expected), np.isnan(values))
        np.testing.assert_allclose(values, expected, rtol=0, atol=1e-12)
        max_abs[method] = float(np.nanmax(np.abs(values - expected)))
        frame[method] = group_label(values)
        np.testing.assert_array_equal(frame[method], scored[OX + "__" + method + "__label"])
    return frame, max_abs


def threshold(frame):
    return np.array([type7(x, .25) for x in frame[list(SCORES[:3])].to_numpy().T])


def reconstruct_counts(frame, method, q):
    event = (frame[list(SCORES[:3])].to_numpy() < q).all(axis=1)
    high = frame[method].eq("pred_S").to_numpy()
    low = frame[method].eq("pred_R").to_numpy()
    return int(sum(event & high)), int(sum(high)), int(sum(event & low)), int(sum(low))


def independent_model(estimates, sources):
    roster = jread(PROTOCOL)["roster"]
    case_index = read(INPUTS / "arm_index.csv").set_index("gsm")
    selected = next((k for k, arms in roster.items() if all(case_index.loc[g, "status"] == "PASS"
                                                            for g in arms.values())), None)
    if selected is None:
        return {"status": "HOLD", "reason": "no pair with two qualified native inputs"}
    actual = estimates[estimates.model.eq(selected)]
    raw, errors, file_hashes = {}, {}, {}
    for condition, gsm in roster[selected].items():
        resources(gsm, 2**30)
        if condition == "DMSO":
            files = control_sources(sources[gsm])
            expected_hash = jread(OLD / "checks/gse296813_download.json")["attempts"][gsm]["sha256"]
            assert sha(files["matrix"]) == expected_hash
        else:
            rec = jread(INPUTS / "icm" / gsm / "qualification.json")
            files = {k: BRANCH / f["path"] for k, f in rec["source_files"].items()}
            assert all(sha(f) == rec["source_files"][k]["sha256"] for k,f in files.items())
        scored = read(BRANCH / case_index.loc[gsm, "case_file"])
        raw[condition], errors[condition] = raw_case(files, scored)
        file_hashes[condition] = {k: sha(f) for k,f in files.items()}
        print("INDEPENDENT_INPUT", selected, condition, errors[condition], flush=True)
        gc.collect()
    replayed = []
    trace = read(TABLES / "cell_support" / (selected + ".csv"))
    for method in METHODS:
        rows = actual[actual.method.eq(method)]
        supported = {}
        for condition in roster[selected]:
            base = rows[rows.condition.eq(condition) & rows.analysis.eq(LOCAL)].iloc[0]
            if base.status != "ESTIMABLE":
                continue
            case = raw[condition]
            arm = case[explicit_support(case, case[method].to_numpy())]
            expected_ids = trace[trace.method.eq(method) & trace.condition.eq(condition)].cell_id.tolist()
            assert arm.cell_id.tolist() == expected_ids, (condition, method, "R4 support ordered IDs")
            supported[condition] = arm
        shared = {}
        if len(supported) == 2:
            covariates = ["depth", "cycle312"]
            lower = np.maximum(supported["DMSO"][covariates].min(), supported["ICM"][covariates].min())
            upper = np.minimum(supported["DMSO"][covariates].max(), supported["ICM"][covariates].max())
            for condition, arm in supported.items():
                take = ((arm[covariates] >= lower) & (arm[covariates] <= upper)).all(axis=1)
                shared[condition] = arm[take]
                expected_ids = trace[trace.method.eq(method) & trace.condition.eq(condition)
                                     & trace.in_common_range].cell_id.tolist()
                assert shared[condition].cell_id.tolist() == expected_ids, (condition, method, "shared range")
        for row in rows[rows.status.eq("ESTIMABLE")].itertuples(index=False):
            arm = supported[row.condition]
            q = threshold(arm if row.analysis == LOCAL else supported["DMSO"])
            np.testing.assert_allclose(q, [getattr(row, name) for name in Q], rtol=0, atol=1e-12)
            if row.analysis == SHARED:
                arm = shared[row.condition]
            got = reconstruct_counts(arm, method, q)
            expect = tuple(getattr(row, name) for name in COLUMNS)
            assert got == expect, (selected, row.condition, method, row.analysis, got, expect)
            e_high, n_high, e_low, n_low = got
            pp = 100*(e_high/n_high - e_low/n_low)
            assert abs(pp - row.high_minus_low_pp) < 1e-11
            replayed.append({"condition": row.condition, "method": method, "analysis": row.analysis,
                             "high_events": e_high, "high_n": n_high, "low_events": e_low, "low_n": n_low,
                             "high_minus_low_pp": pp})
    return {"status": "PASS", "model": selected, "source_sha256": file_hashes, "score_max_abs": errors,
            "reconstructed_rows": replayed, "rank_serialization": "UCell arm values rounded to 15 significant digits like R CSV"}


def audit_tables(est, paired):
    assert len(est) == 48 and len(paired) == 24
    assert not est.duplicated(["model","method","condition","analysis"]).any()
    assert not paired.duplicated(["model","method","analysis"]).any()
    assert est.loc[est.status.eq("HOLD"), COLUMNS + ["high_minus_low_pp"]].isna().all().all()
    assert set(est.gsm) == set(read(INPUTS / "arm_index.csv").gsm)
    assert len(est[est.condition.eq("ICM") & est.analysis.eq(MAIN)]) == 8
    known = est[est.status.eq("ESTIMABLE")]
    assert known[COLUMNS].notna().all().all()
    for arm in ("high", "low"):
        assert (known[arm+"_n"] >= 100).all() and known[arm+"_events"].between(0, known[arm+"_n"]).all()
        np.testing.assert_allclose(known[arm+"_pct"], 100*known[arm+"_events"]/known[arm+"_n"], rtol=0, atol=1e-11)
        np.testing.assert_array_equal(known[arm+"_events"].eq(0), known[arm+"_event_status"].eq("observed_zero"))
    np.testing.assert_allclose(known.high_minus_low_pp, known.high_pct-known.low_pct, rtol=0, atol=1e-11)
    ok = paired[paired.status.eq("BOTH_ARMS_ESTIMABLE")]
    np.testing.assert_allclose(ok.ICM_minus_DMSO_pp, ok.ICM_high_minus_low_pp-ok.DMSO_high_minus_low_pp, rtol=0, atol=1e-11)
    for model, rows in known.groupby("model"):
        trace = read(TABLES / "cell_support" / (model + ".csv"))
        assert not trace.duplicated(["gsm", "method", "cell_id"]).any()
        for row in rows.itertuples(index=False):
            sub = trace[trace.gsm.eq(row.gsm) & trace.method.eq(row.method)]
            event_col = "event_own_arm_q25" if row.analysis == LOCAL else "event_dmso_reference"
            if row.analysis == SHARED:
                sub = sub[sub.in_common_range]
            events = sub[event_col]
            assert events.notna().all()
            for arm, code in (("high", "pred_S"),("low", "pred_R")):
                values = events[sub.label.eq(code)]
                assert (int(values.sum()), len(values)) == (getattr(row, arm+"_events"), getattr(row, arm+"_n"))
    return len(known)


if __name__ == "__main__":
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    events = TABLES / "model_arm_events.csv"
    arms = read(events)
    pairs = read(TABLES / "paired_model_contrasts.csv")
    rows = audit_tables(arms, pairs)
    try:
        case_audit = independent_model(arms, metadata())
    except ValueError as error:
        if not str(error).startswith("resource_HOLD:"):
            raise
        case_audit = {"status": "HOLD", "reason": str(error)}
    receipt = {"time": now(), "protocol_sha256": sha(PROTOCOL), "table_sha256": sha(events),
               "reference_R4_source_sha256": sha(OLD / "scripts/colow.R"), "scipy": scipy_version,
               "scientific_method_gate": jread(REPAIR / "current_repair_release.json")["scientific_method_gate"],
               "independently_recounted_trace_rows": rows, "native_input_independent_replay": case_audit}
    jwrite(CHECKS / "verification.json", receipt)
    print("ARITHMETIC_AND_TRACE_ROWS", rows, "RAW_INPUT_REPLAY", case_audit["status"], flush=True)
