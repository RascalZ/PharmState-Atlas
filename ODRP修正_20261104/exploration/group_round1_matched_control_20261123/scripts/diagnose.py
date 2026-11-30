"""Blind CRC feasibility diagnostic using the frozen expression/detection sampler."""

import ast
from collections import Counter
from datetime import datetime, timedelta, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pandas as pd
import scipy
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.spatial import cKDTree
from scipy.stats import ks_2samp, rankdata

TASK = Path(__file__).resolve().parents[1]
REPAIR = TASK.parents[1]
PROJECT = REPAIR.parent
OLD = TASK.parent / "r3_irinotecan_matched_signature_controls_20261123"
SOURCE = OLD / "scripts/match.py"
COMMON = TASK.parent / "r3_crc_irinotecan_celltypes_20261123/scripts/common.py"
SIGNATURES = TASK.parent / "cross_cancer_independent_validation_20261110/assets/drug_signatures.json"
EXCLUDED_PROGRAM = TASK.parent / "cross_cancer_state_refinement_20261110/metadata/fixed_program_gene_sets.json"
GENCODE = OLD / "inputs/gencode_v44_gene_names.txt"
SKILL = PROJECT / ".agents/skills/statistical-analysis"
RELEASE = REPAIR / "current_repair_release.json"
ERRATA = REPAIR / "cohort/eligibility_errata_20261104.json"
STUDY = "GSE294559"
OLD_BANK = "study_" + STUDY
FRESH_BANK = "crc_blind_seed_v1"
ARCHIVE_BANKS = (OLD_BANK, "shared_primary", "study_Krieger2021_PDAC")
UNITS = tuple(f"{STUDY}_P{i:03d}" for i in range(1, 10))
FEATURES = ("mean_logCP10k", "detection")
ARMS = ("up", "down")
LIMITS = {"mean_logCP10k": .05, "detection": .03}
PLANNED = 199
MIN_PASS = 190
FROZEN = TASK / "protocol.json"
CHECKS = TASK / "checks"
TABLES = TASK / "tables"
NEW = TASK / "controls" / FRESH_BANK


def now():
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def read(path, **options):
    return pd.read_csv(path, encoding="utf-8-sig", float_precision="round_trip", **options)


def receipt(path):
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {"path": path.relative_to(PROJECT).as_posix(),
            "bytes": path.stat().st_size, "sha256": digest}


def check_receipts(rows):
    for row in rows:
        assert receipt(PROJECT / row["path"]) == row, row["path"]


def extract_functions(path, names, scope):
    """Bind only the named frozen functions, without importing task entry points."""
    module = ast.parse(path.read_text(encoding="utf-8-sig"))
    functions = [node for node in module.body
                 if isinstance(node, ast.FunctionDef) and node.name in names]
    assert len(functions) == len(names)
    body = ast.Module(body=functions, type_ignores=[])
    exec(compile(body, str(path), "exec"), scope)
    return scope


def old_path(name, filename):
    return OLD / "controls" / name / filename


def inputs():
    baseline = old_path(OLD_BANK, "attempts.csv").parent
    return [PROJECT / "AGENTS.md", REPAIR / "README.md", RELEASE, ERRATA,
            SKILL / "SKILL.md", SKILL / "references/assumptions_and_diagnostics.md",
            SOURCE, COMMON, SIGNATURES, EXCLUDED_PROGRAM, GENCODE,
            OLD / "protocol.json", OLD / "checks/plan.json",
            OLD / "checks/primary_pre_effect_seal.json",
            OLD / "tables/selected_bank_rejections.csv",
            OLD / "inputs/GSE294559_accepted_sets.json",
            *(baseline / name for name in (
                "attempts.csv", "arm_quality.csv", "mask_unit_order.csv", "mask_supply.csv")),
            *(old_path(bank, name) for bank in ARCHIVE_BANKS
              for name in ("all_sets.json", "bank_receipt.json")),
            *(OLD / "cache" / unit / name for unit in UNITS
              for name in ("feature_profiles.csv.gz", "profile.json"))]


def guard_old_inputs(allowed):
    """Restrict reads of prior project files to the frozen input list."""
    reads = set()
    permitted = set(allowed)
    runtime = Path(sys.prefix)
    writing_flags = os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND

    def audit(event, args):
        if event != "open" or isinstance(args[0], int):
            return
        path = Path(os.path.abspath(os.fsdecode(args[0])))
        if (not path.is_relative_to(PROJECT) or path.is_relative_to(TASK)
                or path.is_relative_to(runtime)):
            return
        if path not in permitted or args[2] & writing_flags:
            raise PermissionError(f"File access outside blind diagnostic scope: {path}")
        reads.add(path)

    sys.addaudithook(audit)
    return reads


def utilities():
    return extract_functions(COMMON, {"save", "write"}, {
        "Path": Path, "pd": pd, "json": json,
    })


def freeze(save):
    assert not FROZEN.exists(), "Protocol already frozen. Use Diagnose or Verify."
    assert not NEW.exists(), "Candidate generation cannot precede the frozen protocol."
    release = load(RELEASE)
    assert RELEASE.parent / release["active_eligibility_errata"] == ERRATA
    assert release["scientific_method_gate"] == "HOLD_FOR_SCIENTIFIC_VALIDATION"
    assert release["allowed_use"] == "algorithm_and_data_chain_diagnostics_only"
    assert not release["allow_full_scientific_analysis"]
    old_seeds = {bank: load(old_path(bank, "bank_receipt.json"))["seed"]
                 for bank in ARCHIVE_BANKS}
    seed_label = f"{old_seeds[OLD_BANK]}|group_round1_matched_control_20261123|CRC|blind_feasibility_v1"
    seed = int.from_bytes(hashlib.sha256(seed_label.encode("ascii")).digest()[:8], "little")
    assert seed not in old_seeds.values()
    save(FROZEN, {
        "frozen_at_beijing": now(),
        "question": "CRC matching availability and repeatability under the unchanged frozen sampler.",
        "scope": {"dataset_id": STUDY, "registered_units": list(UNITS),
                  "independent_donors": 9, "other_banks": "Archived list identity comparisons only."},
        "random_stream": {"generator": "PCG64", "old_bank_seeds": old_seeds,
                          "derivation": "First 8 SHA256 bytes of label, unsigned little-endian.",
                          "label": seed_label, "fresh_bank_name": FRESH_BANK, "seed": seed,
                          "new_draws": PLANNED, "replacements_or_additional_trials": 0},
        "matching": {"same_implementation": receipt(SOURCE), "same_feature_pool": True,
                     "arm_slots": 250, "same_measured_mask_per_slot": True,
                     "genes_unique_within_list_across_arms": True, "k_unused": 24,
                     "limits": {"abs_SMD": .10, "KS": .12, "culture_abs_gap_p95": LIMITS},
                     "preexisting_minimum_match_pass_per_199": MIN_PASS},
        "checks": [
            "Reproduce all archived CRC balance decisions, rejection reasons and accepted memberships.",
            "Report signed culture gaps, empirical p95, maxima and runner-up gaps for both arms.",
            "Compute full-mask supply, initial top-24 / stored-neighbor overlap and max simultaneous"
            " disjoint assignments. This graph produces no scored or replacement signatures.",
            "Record exact signed membership repeats in and across archives and in the new stream.",
            "Run all fixed attempts, retain failures, separate mapped coverage from unassessed model coverage.",
        ],
        "blindness": {
            "allowed_features": ["mean_logCP10k", "detection", "measured mask"],
            "excluded_gene_names_only": "Original fixed 164 cycle outcome genes.",
            "prohibited": ["cycle outcomes", "real or control effects/ranks", "raw or scored cells",
                           "new biological inference or changes to original gates"],
            "ordering": "Freeze, generate all fresh lists, then audit archive and fresh balance.",
        },
        "resources": "Nine frozen profiles; one 199-draw stream; optional same-seed verification replay.",
        "incoming_release_and_old_inputs": [receipt(path) for path in inputs()],
        "frozen_code": [receipt(Path(__file__).resolve()), receipt(TASK / "run.ps1")],
    })
    print(f"FROZEN {FROZEN} seed={seed} attempts={PLANNED}", flush=True)


def check_archive_hashes():
    seals = {row["path"]: row for source in ("plan.json", "primary_pre_effect_seal.json")
             for value in load(OLD / "checks" / source).values() if isinstance(value, list)
             for row in value if isinstance(row, dict) and {"path", "bytes", "sha256"} <= row.keys()}
    check_receipts([seals[path.relative_to(PROJECT).as_posix()]
                    for path in (SOURCE, SIGNATURES, EXCLUDED_PROGRAM, OLD / "protocol.json")])
    for bank in ARCHIVE_BANKS:
        archive = load(old_path(bank, "bank_receipt.json"))
        files = {row["path"]: row for row in archive["files"]}
        names = ("all_sets.json", "arm_quality.csv", "attempts.csv",
                 "mask_supply.csv", "mask_unit_order.csv") if bank == OLD_BANK else ("all_sets.json",)
        check_receipts([files[old_path(bank, file).relative_to(PROJECT).as_posix()] for file in names])
    for unit in UNITS:
        checked, = load(OLD / "cache" / unit / "profile.json")["files"]
        assert checked["path"] == (OLD / "cache" / unit / "feature_profiles.csv.gz").relative_to(PROJECT).as_posix()
        check_receipts([checked])


def sampler(root, write, save):
    signature = next(row for row in load(SIGNATURES) if row["signature_id"] == "sig-20898")
    truth = {"id": "REAL", **{arm: signature[arm] for arm in ARMS}}
    assert signature["study"] == "GDSC" and len(set(truth["up"] + truth["down"])) == 500
    assert all(len(truth[arm]) == 250 for arm in ARMS)
    exclude = load(EXCLUDED_PROGRAM)["cycle_program"]["common_raw4_remove_all11"]
    assert len(set(exclude)) == 164
    named_off_axis = set(GENCODE.read_text(encoding="utf-8").splitlines())
    assert len(named_off_axis) > 40000
    scope = {"ROOT": root, "CACHE": OLD / "cache", "read": read, "write": write,
             "save": save, "load": load, "ack": receipt, "verify": check_receipts,
             "now": now, "real": lambda: truth, "outcomes": lambda: exclude,
             "genes_off_axis": lambda: named_off_axis, "genes_off": named_off_axis,
             "np": np, "pd": pd, "re": re, "cKDTree": cKDTree, "rankdata": rankdata,
             "ks_2samp": ks_2samp, "Counter": Counter}
    return extract_functions(SOURCE, {"bank", "profiles", "pmean", "study_features", "reason"}, scope)


def roster():
    ro = read(old_path(OLD_BANK, "mask_unit_order.csv"))
    assert tuple(ro.unit_id) == UNITS and ro.donor_id.nunique() == 9
    assert ro.dataset_id.eq(STUDY).all() and ro.bit_position.tolist() == list(range(9))
    return ro


def signature_key(row):
    return tuple(tuple(sorted(row[arm])) for arm in ARMS)


def identity_table(archives, fresh, prior_qc, new_qc):
    old_names = {}
    for bank, rows in archives.items():
        assert len(rows) == PLANNED
        for row in rows:
            old_names.setdefault(signature_key(row), []).append(f"{bank}/{row['id']}")
    old_valid = {signature_key(row) for row in archives[OLD_BANK] if row["id"] in prior_qc}
    new_valid = {signature_key(row) for row in fresh if row["id"] in new_qc}
    fresh_names = {}
    records = []
    for row in fresh:
        key = signature_key(row)
        records.append({
            "bank": FRESH_BANK, "set_id": row["id"],
            "signed_gene_set_sha256": hashlib.sha256(json.dumps(key, ensure_ascii=False).encode()).hexdigest(),
            "match_pass": row["id"] in new_qc, "other_fresh_set_id": fresh_names.get(key, ""),
            "archived_bank_and_set": "|".join(old_names.get(key, ())),
            "exact_old_match": key in old_names, "unique_within_fresh_so_far": key not in fresh_names,
        })
        fresh_names.setdefault(key, row["id"])
    counts = {"archived_attempts": sum(map(len, archives.values())),
              "archived_unique_signed_lists": len(old_names),
              "fresh_unique_signed_lists": len(fresh_names),
              "fresh_exact_archive_repeats": int(sum(row["exact_old_match"] for row in records)),
              "fresh_exact_within_stream_repeats": len(fresh) - len(fresh_names),
              "new_unique_matching_pass_after_excluding_all_archives": len(new_valid - old_names.keys()),
              "old_and_fresh_crc_qc_pass_distinct_inventory_only": len(old_valid | new_valid)}
    return pd.DataFrame(records), counts


def ks_distance(a, b):
    values = np.unique(np.r_[a, b])
    return float(np.max(np.abs(np.searchsorted(np.sort(a), values, side="right")
                               - np.searchsorted(np.sort(b), values, side="right")))) / len(a)


def audit_balance(bank, signatures, attempts, arm_quality, ro, frozen, axis, index, cube):
    """Recalculate all matching statistics and keep donor-specific signed gaps."""
    real = frozen["real"]()
    assert len(signatures) == len(attempts) == PLANNED and len(arm_quality) == PLANNED * 4
    quality = arm_quality.set_index(["set_id", "arm", "feature"], verify_integrity=True)
    masks_present = np.isfinite(cube[:, :, 0])
    assert np.array_equal(masks_present, np.isfinite(cube[:, :, 1]))
    ranges = dict(detection=(0, 1), mean_logCP10k=(0, np.inf))
    for j, feature in enumerate(FEATURES):
        values = cube[:, :, j][masks_present]
        assert values.min() >= ranges[feature][0] and values.max() <= ranges[feature][1]
    old_indices = {arm: np.array([index[g] for g in real[arm]]) for arm in ARMS}
    targets = {arm: cube[genes] for arm, genes in old_indices.items()}
    donor_means = {arm: np.nanmean(values, axis=0) for arm, values in targets.items()}
    archive_flags = attempts.set_index("set_id", verify_integrity=True)
    table = []
    maximum_error = 0.0
    exclusions = set(real["up"] + real["down"]) | set(frozen["outcomes"]())
    for row in signatures:
        set_id = row["id"]
        assert len(set(row["up"] + row["down"])) == 500
        assert not any(g in exclusions or re.sub(r"\.\d+$", "", g) in exclusions
                       for g in row["up"] + row["down"])
        failures = []
        entry = archive_flags.loc[set_id]
        for arm in ARMS:
            chosen = cube[[index[g] for g in row[arm]]]
            target = targets[arm]
            measured = np.isfinite(target[:, :, 0])
            assert np.array_equal(measured, np.isfinite(chosen[:, :, 0]))
            assert np.all(measured == measured[:, :1]), "CRC is one platform with a common axis."
            mapping = measured.sum(axis=0)
            assert (mapping == (246 if arm == "up" else 244)).all()
            gaps = np.nanmean(chosen, axis=0) - donor_means[arm]
            for j, feature in enumerate(FEATURES):
                delta = gaps[:, j]
                abs_delta = abs(delta)
                p95 = float(np.percentile(abs_delta, 95, method="linear"))
                biggest = np.sort(abs_delta)[-2:]
                assert np.isclose(p95, .4 * biggest[0] + .6 * biggest[1], rtol=0, atol=1e-12)
                a = target[measured[:, 0], :, j].mean(axis=1)
                b = chosen[measured[:, 0], :, j].mean(axis=1)
                smd = (b.mean() - a.mean()) / np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
                ks = ks_distance(a, b)
                archived = quality.loc[set_id, arm, feature]
                expected = [a.mean(), b.mean(), smd, ks, p95, abs_delta.max()]
                observed = archived[["mean_real", "mean_control", "SMD", "KS",
                                     "unit_p95_abs_gap", "unit_max_abs_gap"]].to_numpy(dtype=float)
                error = float(np.max(np.abs(np.array(expected) - observed)))
                assert error < 1e-12, (bank, set_id, arm, feature, error)
                maximum_error = max(maximum_error, error)
                bypass = [rule for rule, failed in (
                    ("abs_SMD_gt_0.10", abs(smd) > .10), ("KS_gt_0.12", ks > .12),
                    ("per_unit_p95_gap_above_limit", p95 > LIMITS[feature])) if failed]
                assert bool(archived.qualified) == (not bypass)
                assert ("" if pd.isna(archived.reason) else archived.reason) == ";".join(bypass)
                failures.extend([arm + "_" + feature + "_" + ";".join(bypass)] if bypass else [])
                for i, unit in enumerate(ro.itertuples(index=False)):
                    table.append({"bank": bank, "set_id": set_id, "donor_id": unit.donor_id,
                                  "unit_id": unit.unit_id, "arm": arm, "feature": feature,
                                  "mapped_template_genes": int(mapping[i]), "mapped_control_genes": int(mapping[i]),
                                  "real_arm_mean": donor_means[arm][i, j],
                                  "control_arm_mean": donor_means[arm][i, j] + delta[i],
                                  "signed_gap_control_minus_template": delta[i], "absolute_gap": abs_delta[i],
                                  "local_gap_gt_culture_p95_limit": abs_delta[i] > LIMITS[feature],
                                  "among_largest_two_gaps": abs_delta[i] >= biggest[0],
                                  "largest_gap_in_set": abs_delta[i] >= biggest[1],
                                  "culture_p95_abs_gap": p95,
                                  "culture_p95_gt_limit": p95 > LIMITS[feature],
                                  "match_pass": bool(entry.match_pass),
                                  "control_model_coverage": "NOT_ASSESSED_IN_THIS_DIAGNOSTIC"})
        assert bool(entry.generated) and bool(entry.match_pass) == (not failures)
        assert ("" if pd.isna(entry.reason) else entry.reason) == ";".join(failures)
    return pd.DataFrame(table), maximum_error


def candidate_neighbors(frozen, ro, axis, index, cube):
    """Recover the frozen retained neighborhoods for diagnostic graph counts."""
    features = frozen["study_features"](ro, cube)[0][STUDY]
    valid = np.isfinite(features[:, 0])
    assert np.array_equal(valid, np.isfinite(features[:, 1]))
    assert np.all(np.isfinite(cube[:, :, 0]) == valid[:, None])
    truth = frozen["real"]()
    off_axis = frozen["genes_off"]
    blocked = set(truth["up"] + truth["down"]) | set(frozen["outcomes"]())
    eligible = np.array([
        gene not in blocked and not gene.startswith("__")
        and re.sub(r"\.\d+$", "", gene) not in blocked
        and not (re.search(r"\.\d+$", gene) and re.sub(r"\.\d+$", "", gene) in index
                 and gene not in off_axis)
        for gene in axis
    ])
    measured_pool = np.flatnonzero(valid & eligible)
    off_axis_pool = np.flatnonzero(~valid & eligible & np.array([g in off_axis for g in axis]))
    templates = np.array([index[gene] for arm in ARMS for gene in truth[arm]])
    measured_slots = valid[templates]
    coords = np.zeros((len(axis), 4))
    for j in range(2):
        x = features[valid, j]
        coords[valid, 2 * j] = (x - x.mean()) / max(x.std(), 1e-12)
        coords[valid, 2 * j + 1] = (rankdata(x, method="average") / len(x) - .5) * .5
    size = min(len(measured_pool), int(measured_slots.sum()) + 32)
    distance, local = cKDTree(coords[measured_pool]).query(coords[templates[measured_slots]], k=size)
    local = measured_pool[local]
    neighbors = [hits[np.lexsort((hits, d))] for hits, d in zip(local, distance)]
    observed = read(old_path(OLD_BANK, "mask_supply.csv")).set_index("measured_mask")
    assert (len(measured_pool), len(off_axis_pool)) == tuple(observed.loc[[511, 0], "available_candidates"])
    assert (int(measured_slots.sum()), int((~measured_slots).sum())) == tuple(
        observed.loc[[511, 0], "template_slots"])
    return templates, measured_slots, neighbors, len(measured_pool), len(off_axis_pool)


def graph_counts(neighbors, slot_arms, axis_size, label):
    bins = {arm: np.unique(np.concatenate([row for row, a in zip(neighbors, slot_arms) if a == arm]))
            for arm in ARMS}
    shared = np.intersect1d(bins["up"], bins["down"])
    rows = []
    for arm in ("both", *ARMS):
        population = [row for row, a in zip(neighbors, slot_arms) if arm in ("both", a)]
        columns = np.concatenate(population)
        row_ids = np.repeat(np.arange(len(population)), [len(row) for row in population])
        graph = csr_matrix((np.ones(len(columns), dtype=np.int8), (row_ids, columns)),
                           shape=(len(population), axis_size))
        matched = maximum_bipartite_matching(graph, perm_type="column")
        rows.append({"window": label, "arm": arm, "slots": len(population),
                     "unique_candidates": len(np.unique(columns)), "shared_between_up_and_down": len(shared),
                     "slots_with_all_candidates_also_in_other_arm": (
                         int(sum(np.isin(row, shared).all() for row in population)) if arm != "both" else ""),
                     "max_simultaneous_distinct_genes": int((matched >= 0).sum())})
    return rows


def supply_tables(frozen, ro, axis, index, cube, banks):
    slots, measured, neighbors, pool_size, off_size = candidate_neighbors(frozen, ro, axis, index, cube)
    by_position = dict(zip(np.flatnonzero(measured), neighbors))
    arms = np.repeat(ARMS, 250)[measured]
    top24 = [row[:24] for row in neighbors]
    pool_rows = graph_counts(top24, arms, len(axis), "initial_top24")
    pool_rows += graph_counts(neighbors, arms, len(axis), "full_original_retained")
    pool_rows += [
        {"window": "exact_measured_mask_before_knn", "arm": "both", "slots": int(measured.sum()),
         "unique_candidates": pool_size, "max_simultaneous_distinct_genes": int(measured.sum())},
        {"window": "off_axis_exact_mask", "arm": "both", "slots": int((~measured).sum()),
         "unique_candidates": off_size, "max_simultaneous_distinct_genes": int((~measured).sum())},
    ]
    top_unions = {arm: set(np.concatenate([row for row, a in zip(top24, arms) if a == arm]))
                  for arm in ARMS}
    slot_rows = []
    for bank, signatures in banks.items():
        for pos, gene_i in enumerate(slots):
            arm = ARMS[pos // 250]
            slot = pos % 250
            choices = [row[arm][slot] for row in signatures]
            row = {"bank": bank, "arm": arm, "slot": slot + 1, "template_gene": axis[gene_i],
                   "mapped_in_all_nine_donors": bool(measured[pos]),
                   "exact_mask_candidate_pool": pool_size if measured[pos] else off_size,
                   "different_genes_drawn": len(set(choices))}
            if measured[pos]:
                neighbors_here = by_position[pos]
                rank = {axis[hit]: i + 1 for i, hit in enumerate(neighbors_here)}
                ranks = np.array([rank[gene] for gene in choices])
                other_arm = ARMS[1 - pos // 250]
                row.update(retained_neighbors=len(rank), initial_top24_other_arm_overlap=int(
                    sum(hit in top_unions[other_arm] for hit in neighbors_here[:24])),
                    median_draw_rank=float(np.median(ranks)), max_draw_rank=int(ranks.max()),
                    draws_past_initial_24=int((ranks > 24).sum()))
            slot_rows.append(row)
    return pd.DataFrame(pool_rows), pd.DataFrame(slot_rows)


def summarize_donors(gaps):
    rows = []
    columns = ["bank", "arm", "feature", "donor_id", "unit_id"]
    for key, block in gaps.groupby(columns, sort=False):
        tail = block.loc[block.culture_p95_gt_limit]
        delta = block.signed_gap_control_minus_template
        rows.append(dict(zip(columns, key), n_generated=len(block),
                         n_pass_whole_bank_balance=int(block.match_pass.sum()),
                         n_exact_gene_coverage=int((block.mapped_template_genes == block.mapped_control_genes).sum()),
                         mapped_template_genes=int(block.mapped_template_genes.iloc[0]),
                         template_arm_mean=float(block.real_arm_mean.iloc[0]),
                         median_signed_gap=float(delta.median()), min_signed_gap=float(delta.min()),
                         max_signed_gap=float(delta.max()), n_local_abs_gap_above_limit=int(block.local_gap_gt_culture_p95_limit.sum()),
                         n_feature_p95_failures=len(tail),
                         n_local_abs_gap_above_limit_in_p95_failures=int(tail.local_gap_gt_culture_p95_limit.sum()),
                         n_largest_gap_in_p95_failures=int(tail.largest_gap_in_set.sum()),
                         n_largest_two_gaps_in_p95_failures=int(tail.among_largest_two_gaps.sum()),
                         model_coverage="NOT_ASSESSED_IN_THIS_DIAGNOSTIC"))
    return pd.DataFrame(rows)


def rejection_report(attempts):
    rows = []
    for bank, failed in attempts.loc[~attempts.match_pass].groupby("bank", sort=False):
        for reason, block in failed.groupby("reason", sort=False):
            rows.append({"bank": bank, "reason": reason, "n_sets": len(block),
                         "set_ids": "|".join(block.set_id)})
    result = pd.DataFrame(rows)
    old = read(OLD / "tables/selected_bank_rejections.csv")
    original = old.loc[old.dataset_id.eq(STUDY), result.columns]
    actual = result.loc[result.bank.eq(OLD_BANK)]
    pd.testing.assert_frame_equal(original.sort_values("reason").reset_index(drop=True),
                                  actual.sort_values("reason").reset_index(drop=True))
    return result


def run(plan, external_reads, write, save):
    ro = roster()
    frozen = sampler(TASK, write, save)
    fresh, fresh_attempts = frozen["bank"](ro, FRESH_BANK, plan["random_stream"]["seed"])
    old_attempts = read(old_path(OLD_BANK, "attempts.csv"))
    archives = {bank: load(old_path(bank, "all_sets.json")) for bank in ARCHIVE_BANKS}
    older = archives[OLD_BANK]
    axis, index, cube = frozen["profiles"](ro)
    chunks = ((OLD_BANK, older, old_attempts, old_path(OLD_BANK, "arm_quality.csv")),
              (FRESH_BANK, fresh, fresh_attempts, NEW / "arm_quality.csv"))
    audits = [audit_balance(bank, sigs, tries, read(quality), ro, frozen, axis, index, cube)
              for bank, sigs, tries, quality in chunks]
    gaps = pd.concat([block for block, _ in audits], ignore_index=True)
    donor_table = summarize_donors(gaps)
    accepted = old_attempts.loc[old_attempts.match_pass, "set_id"].tolist()
    expect_accepted = [r for r in older if r["id"] in accepted]
    assert expect_accepted == load(OLD / "inputs/GSE294559_accepted_sets.json")
    candidate_ids, identity_counts = identity_table(archives, fresh, set(accepted), set(
        fresh_attempts.loc[fresh_attempts.match_pass, "set_id"]))
    supply, slots = supply_tables(frozen, ro, axis, index, cube, {OLD_BANK: older, FRESH_BANK: fresh})
    attempts = pd.concat([old_attempts, fresh_attempts], ignore_index=True)
    rejects = rejection_report(attempts)
    files = {
        "list_identity.csv": candidate_ids, "donor_balance_summary.csv": donor_table,
        "candidate_pool_supply.csv": supply, "slot_supply_and_draws.csv": slots,
        "rejection_reconciliation.csv": rejects, "all_match_attempts.csv": attempts,
        "culture_arm_feature_gaps.csv.gz": gaps,
    }
    for name, table in files.items():
        write(TABLES / name, table, gz=name.endswith(".gz"))
    summaries = []
    for bank, _, tries, quality in chunks:
        passed = int(tries.match_pass.sum())
        a = read(quality)
        d = a.loc[a.arm.eq("down") & a.feature.eq("detection")]
        stats = d.unit_p95_abs_gap
        part = gaps.loc[gaps.bank.eq(bank)]
        net = slots.loc[slots.bank.eq(bank)]
        summaries.append({
            "bank": bank, "planned": PLANNED, "generated": int(tries.generated.sum()),
            "match_pass": passed, "match_fail": PLANNED - passed, "passes_190_out_of_199": passed >= MIN_PASS,
            "any_SMD_failures": int(a.loc[a.SMD.abs().gt(.10), "set_id"].nunique()),
            "any_KS_failures": int(a.loc[a.KS.gt(.12), "set_id"].nunique()),
            "down_detection_p95_failures": int(stats.gt(.03).sum()),
            "down_detection_p95_quantiles": {str(q): float(stats.quantile(q)) for q in (0, .5, .9, .95, 1)},
            "down_detection_abs_study_mean_gap_median": float((d.mean_control - d.mean_real).abs().median()),
            "donors_with_unchanged_exact_gene_mapping": part.donor_id.nunique(),
            "n_genes_assay_mapped_up_down_each_donor": [246, 244],
            "donor_model_coverage_this_diagnostic": "NOT_ASSESSED",
            "draws_outside_original_initial_top24_by_arm": {
                arm: int(net.loc[net.arm.eq(arm), "draws_past_initial_24"].sum()) for arm in ARMS},
            "scope": "Gene-matching balance only.",
        })
    check_receipts(plan["incoming_release_and_old_inputs"] + plan["frozen_code"])
    # Any later source access remains restricted by the same hook.
    save(CHECKS / "execution.json", {
        "completed_at_beijing": now(), "status": "PASS_DIAGNOSTIC_INTEGRITY",
        "summaries": summaries, "identities": identity_counts, "original_frozen_190_gate_retained": True,
        "maximum_abs_difference_independent_qc": max(err for _, err in audits),
        "prior_accepted_memberships_and_rejection_reasons_match": True,
        "outside_current_task_project_read_paths": sorted(p.relative_to(PROJECT).as_posix() for p in external_reads),
        "all_frozen_inputs_unchanged": True, "no_cycle_outcome_or_score_access": True,
        "qualification": "No scores, cell-level models, outcomes or ranking were evaluated.",
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__,
                    "pandas": pd.__version__, "scipy": scipy.__version__},
        "evidence": [receipt(TABLES / name) for name in files] +
                    [receipt(path) for path in sorted(NEW.iterdir()) if path.is_file()],
    })
    print(json.dumps({"banks": summaries, "identity": identity_counts}, ensure_ascii=False, indent=2), flush=True)


def verify_replay(plan, write, save):
    evidence = load(CHECKS / "execution.json")
    check_receipts(evidence["evidence"])
    with TemporaryDirectory(prefix="same_stream_", dir=CHECKS) as temp:
        stage = Path(temp)
        generate = sampler(stage, write, save)["bank"]
        generate(roster(), FRESH_BANK, plan["random_stream"]["seed"])
        filenames = ["all_sets.json", "attempts.csv", "arm_quality.csv", "mask_supply.csv",
                     "mask_unit_order.csv", "slot_mapping.csv.gz"]
        for filename in filenames:
            base = receipt(NEW / filename)
            got = receipt(stage / "controls" / FRESH_BANK / filename)
            assert (base["bytes"], base["sha256"]) == (got["bytes"], got["sha256"]), filename
    check_receipts(plan["incoming_release_and_old_inputs"] + plan["frozen_code"])
    save(CHECKS / "same_stream_verification.json", {
        "completed_at_beijing": now(), "status": "PASS_SAME_STREAM_REPLAY",
        "byte_identical_files": filenames, "lists_verified": PLANNED,
        "new_random_attempts_added": 0, "old_input_hashes_identical": True,
    })
    print(f"VERIFIED all {PLANNED} fixed fresh draws and {len(filenames)} byte-identical files", flush=True)


def main(stage):
    external_reads = guard_old_inputs(inputs())
    tools = utilities()
    save, write = tools["save"], tools["write"]
    if stage == "freeze":
        freeze(save)
        return
    plan = load(FROZEN)
    check_receipts(plan["incoming_release_and_old_inputs"] + plan["frozen_code"])
    check_archive_hashes()
    if stage == "diagnose":
        run(plan, external_reads, write, save)
    elif stage == "verify":
        verify_replay(plan, write, save)
    else:
        raise ValueError(f"Unknown stage {stage}")


if __name__ == "__main__":
    main(sys.argv[1])
