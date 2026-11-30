"""Freeze, generate and verify conditional blind CRC control banks."""

import ast
import difflib
import hashlib
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import ModuleType

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np

TASK = Path(__file__).resolve().parents[1]
REPAIR = TASK.parents[1]
PROJECT = REPAIR.parent
FIRST = TASK.parent / "group_round1_matched_control_20261123"
OLD = TASK.parent / "r3_irinotecan_matched_signature_controls_20261123"
OLD_BANK = "study_GSE294559"
PRIOR_BANK = "crc_blind_seed_v1"
STUDY = "GSE294559"
UNITS = [f"{STUDY}_P{i:03d}" for i in range(1, 10)]
NAMES = {"A": "crc_donor_detection_A", "B": "crc_donor_detection_B"}
FIRST_CODE = FIRST / "scripts/diagnose.py"
FIRST_PLAN = FIRST / "protocol.json"
FIRST_DONE = FIRST / "checks/execution.json"
FIRST_REPLAY = FIRST / "checks/same_stream_verification.json"
SOURCE = OLD / "scripts/match.py"
RELEASE = REPAIR / "current_repair_release.json"
ERRATA = REPAIR / "cohort/eligibility_errata_20261104.json"
REGISTRY = REPAIR / "supervision/registry.json"
SKILL = PROJECT / ".agents/skills/statistical-analysis"
PROTOCOL = TASK / "protocol.json"
CHECK = TASK / "checks"
TABLE = TASK / "tables"
DATA_FILES = ("all_sets.json", "attempts.csv", "arm_quality.csv", "mask_supply.csv",
              "mask_unit_order.csv", "slot_mapping.csv.gz")


def source_paths():
    common = TASK.parent / "r3_crc_irinotecan_celltypes_20261123/scripts/common.py"
    return [
        PROJECT / "AGENTS.md", REPAIR / "README.md", RELEASE, ERRATA, REGISTRY,
        SKILL / "SKILL.md", SKILL / "references/assumptions_and_diagnostics.md",
        FIRST_PLAN, FIRST_CODE, FIRST_DONE, FIRST_REPLAY,
        SOURCE, common,
        TASK.parent / "cross_cancer_independent_validation_20261110/assets/drug_signatures.json",
        TASK.parent / "cross_cancer_state_refinement_20261110/metadata/fixed_program_gene_sets.json",
        OLD / "inputs/gencode_v44_gene_names.txt",
        *(OLD / "cache" / unit / "feature_profiles.csv.gz" for unit in UNITS),
        *(OLD / "controls" / OLD_BANK / name for name in (
            "mask_unit_order.csv", "mask_supply.csv", "arm_quality.csv", "all_sets.json")),
        *(OLD / "controls" / name / "all_sets.json" for name in ("shared_primary", "study_Krieger2021_PDAC")),
        *(FIRST / "controls" / PRIOR_BANK / name for name in ("arm_quality.csv", "all_sets.json")),
        *(FIRST / "tables" / name for name in ("all_match_attempts.csv", "donor_balance_summary.csv")),
    ]


def restrict_project_reads():
    permitted = set(source_paths())
    opened = set()
    write_flags = os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND
    runtime = Path(sys.prefix)

    def guard(event, args):
        if event != "open" or isinstance(args[0], int):
            return
        path = Path(os.path.abspath(os.fsdecode(args[0])))
        if not path.is_relative_to(PROJECT) or path.is_relative_to(runtime) or path.is_relative_to(TASK):
            return
        if path not in permitted or args[2] & write_flags:
            raise PermissionError(f"Unlisted prior project input or prior-file write: {path}")
        opened.add(path)

    sys.addaudithook(guard)
    return opened


READ_PATHS = restrict_project_reads()
prior = ModuleType("first_round_readonly")
prior.__file__ = str(FIRST_CODE)
exec(compile(FIRST_CODE.read_text(encoding="utf-8-sig"), str(FIRST_CODE), "exec"), vars(prior))
io = prior.utilities()
save, write = io["save"], io["write"]
load, read, receipt = prior.load, prior.read, prior.receipt


def euclidean_coordinates(base, cube):
    detection = cube[:, :, 1]
    measured = np.isfinite(detection[:, 0])
    assert cube.shape[1:] == (9, 2) and base.shape == (cube.shape[0], 4)
    assert np.array_equal(np.isfinite(cube[:, :, 0]), np.isfinite(detection))
    assert np.all(np.isfinite(detection) == measured[:, None])
    actual = detection[measured]
    assert np.all((actual >= 0) & (actual <= 1))
    residual = actual - actual.mean(axis=1, keepdims=True)
    sd = residual.std(axis=0, ddof=0)
    if not np.all(np.isfinite(sd) & (sd > 1e-12)):
        raise ValueError("A donor-specific detection deviation has undefined or negligible scale.")
    added = np.zeros((len(measured), 9))
    added[measured] = (residual - residual.mean(axis=0)) / sd / np.sqrt(9)
    return np.column_stack([base, added])


def distance_adaptation():
    text = SOURCE.read_text(encoding="utf-8-sig")
    node = next(n for n in ast.parse(text).body if isinstance(n, ast.FunctionDef) and n.name == "bank")
    original = ast.get_source_segment(text, node)
    changed = original
    # Only nearest-neighbor construction sees the augmented coordinates. The original
    # slot priority, draw, ties, mask, exclusion and qualification code is left intact.
    for old, new in (
        ("coords=np.array(coords).T", "coords=np.array(coords).T\n    distance_coords=euclidean_coordinates(coords,cube)"),
        ("cKDTree(coords[pool])", "cKDTree(distance_coords[pool])"),
        ("tree.query(coords[src],k=k)", "tree.query(distance_coords[src],k=k)"),
    ):
        assert changed.count(old) == 1, old
        changed = changed.replace(old, new)
    return original, changed


def audit_first_receipts():
    frozen, completed = load(FIRST_PLAN), load(FIRST_DONE)
    prior_hashes = {row["path"]: row for row in frozen["incoming_release_and_old_inputs"] +
                    frozen["frozen_code"] + completed["evidence"]}
    # A previous receipt excludes its own bytes, and the registry is a governance input.
    newly_fingerprinted = {FIRST_PLAN, FIRST_DONE, FIRST_REPLAY, REGISTRY}
    evidence = [prior_hashes[path.relative_to(PROJECT).as_posix()] for path in source_paths()
                if path not in newly_fingerprinted]
    prior.check_receipts(evidence)
    assert load(FIRST_REPLAY)["status"] == "PASS_SAME_STREAM_REPLAY"
    assert [b["match_pass"] for b in completed["summaries"]] == [170, 175]
    release = load(RELEASE)
    assert RELEASE.parent / release["active_eligibility_errata"] == ERRATA
    assert release["allowed_use"] == "algorithm_and_data_chain_diagnostics_only"
    assert release["scientific_method_gate"] == "HOLD_FOR_SCIENTIFIC_VALIDATION"
    assert not release["allow_full_scientific_analysis"] and not release["allow_production_website_import"]
    assert STUDY not in load(ERRATA)["overrides"]
    return frozen


def freeze():
    assert not PROTOCOL.exists() and not (TASK / "controls").exists(), "A frozen run already exists."
    first = audit_first_receipts()
    roster = prior.roster()
    assert roster.unit_id.tolist() == UNITS
    entropy = [first["random_stream"]["seed"], 20261123, 2, 20898]
    children = np.random.SeedSequence(entropy).spawn(2)
    seeds = {label: int(child.generate_state(1, dtype=np.uint64)[0]) for label, child in zip(NAMES, children)}
    increments = {label: str(np.random.default_rng(seed).bit_generator.state["state"]["inc"])
                  for label, seed in seeds.items()}
    assert len(set(increments.values())) == len(set(seeds.values())) == 2
    past = set(first["random_stream"]["old_bank_seeds"].values()) | {first["random_stream"]["seed"]}
    assert not (past & set(seeds.values()))
    original, adapted = distance_adaptation()
    CHECK.mkdir(parents=True, exist_ok=True)
    diff_file = CHECK / "sampler_distance_only.diff"
    diff_file.write_text("".join(difflib.unified_diff(
        original.splitlines(keepends=True), adapted.splitlines(keepends=True),
        fromfile="frozen/match.py::bank", tofile="round2/match.py::bank")), encoding="utf-8")
    code = [TASK / "冻结方法.md", TASK / "run.ps1", Path(__file__).resolve(),
            TASK / "scripts/review.py", diff_file]
    plan = {
        "time_beijing": prior.now(), "task_id": "b0f7510e710d41c3",
        "scope": {"dataset": STUDY, "signature": "GDSC sig-20898", "units": UNITS,
                  "donor_ids": roster.donor_id.tolist(), "release": load(RELEASE)["scientific_method_gate"]},
        "distance": {
            "squared_formula": "D0^2 + sum_d[(z_d(g)-z_d(h))^2]/9",
            "r_d": "p(g,d) minus equal-donor mean p(g,.)",
            "z_d": "Center r_d and divide by its ddof=0 SD over all assay-measured genes.",
            "new_coordinates": "z_d / sqrt(9) for each of the 9 donors; old four coordinates unmodified",
            "weight_basis": "Unit variance for the donor block in total; equal coefficients on donor-z scale.",
            "unchanged_slot_order": "Original four-coordinate norm; exact old mask and original gene-order tie breaks.",
            "constant_or_incomplete_donor_input": "HOLD before drawing; no weight or donor substitution.",
        },
        "seeds": seeds, "seed_derivation": {"SeedSequence_entropy": entropy, "spawn_keys": [[0], [1]],
            "operation": "For each spawned child take one uint64 of generate_state and initialize PCG64.",
            "PCG64_increment_decimal": increments},
        "rules": {"registered_donors": 9, "per_bank_planned": 199, "min_pass_per_bank": 190,
                  "max_new_draws": 398, "abs_SMD_max": .10, "KS_max": .12,
                  "culture_abs_gap_p95_limits": {"mean_logCP10k": .05, "detection": .03},
                  "B_trigger": "Sealed A with all independent checks and >=190/199 match-pass.",
                  "stop": "Under quota in A: no B. Under quota in B: stop. No tuning or replacement draws.",
                  "resources": "Only local CPU, one generator at a time. Same-seed verification adds no new lists."},
        "outputs_planned": ["full attempts and gene lists", "all arm × feature × donor gaps",
            "all-list balance summaries", "signed full- and measured-list identity",
            "within-bank and cross-bank measured signed Jaccard", "original-versus-augmented top-24 neighborhoods"],
        "input_whitelist": [receipt(path) for path in source_paths()], "frozen_implementation": [receipt(p) for p in code],
        "scientific_status": "Matching diagnostic only, no cycle, scores, effects or rank data.",
        "versions": {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": prior.scipy.__version__,
                     "pandas": prior.pd.__version__},
    }
    save(PROTOCOL, plan)
    registry = load(REGISTRY)
    save(CHECK / "skill_start.json", {
        "time_beijing": plan["time_beijing"], "skill": receipt(SKILL / "SKILL.md"),
        "reference": receipt(SKILL / "references/assumptions_and_diagnostics.md"),
        "role": "primary", "use": "Predefined balance diagnostics, evaluation denominators and inference limits.",
        "thread_in_central_registry": any(row["thread_id"] == os.environ.get("CODEX_THREAD_ID")
                                          for row in registry["allowed_threads"]),
        "local_supervision_record": True, "task_id": plan["task_id"],
        "input_manifest_and_limits": receipt(PROTOCOL),
    })
    print("FROZEN", plan["time_beijing"], seeds, flush=True)


def check_plan():
    plan = load(PROTOCOL)
    prior.check_receipts(plan["input_whitelist"] + plan["frozen_implementation"])
    assert receipt(PROTOCOL) == load(CHECK / "skill_start.json")["input_manifest_and_limits"]
    return plan


def configured_sampler(root):
    scope = prior.sampler(root, write, save)
    scope["euclidean_coordinates"] = euclidean_coordinates
    original, changed = distance_adaptation()
    assert original != changed
    exec(compile(changed, str(CHECK / "sampler_distance_only.diff"), "exec"), scope)
    return scope


def gate_file(label):
    return CHECK / f"bank_{label}_gate.json"


def included_labels():
    a, b = (load(gate_file(label)) for label in NAMES)
    assert a["attempts"] == 199 and (a["qualified"] >= 190) == (b["attempts"] == 199)
    return ["A", "B"] if b["attempts"] else ["A"]


def produce(label):
    plan = check_plan()
    name, seed = NAMES[label], plan["seeds"][label]
    if label == "B":
        a = load(gate_file("A"))
        prior.check_receipts(a["evidence"])
        assert a["protocol"] == receipt(PROTOCOL) and a["attempts"] == 199
        if a["qualified"] < 190:
            assert not (TASK / "controls" / name).exists()
            save(gate_file("B"), {"bank": name, "seed": seed, "attempts": 0, "qualified": None,
                 "reason": "NOT_TRIGGERED_A_BELOW_190", "A_receipt": receipt(gate_file("A")),
                 "protocol": receipt(PROTOCOL), "time_beijing": prior.now(), "evidence": []})
            print("B_NOT_TRIGGERED", a["qualified"], "/199", flush=True)
            return
    if gate_file(label).exists():
        recorded = load(gate_file(label))
        prior.check_receipts(recorded["evidence"])
        assert recorded["protocol"] == receipt(PROTOCOL) and recorded["seed"] == seed
        print("SEALED", name, recorded["qualified"], "/199", flush=True)
        return
    ro, frozen = prior.roster(), configured_sampler(TASK)
    sets, attempts = frozen["bank"](ro, name, seed)
    bank_dir = TASK / "controls" / name
    axis, index, cube = frozen["profiles"](ro)
    gaps, error = prior.audit_balance(name, sets, attempts, read(bank_dir / "arm_quality.csv"),
                                      ro, frozen, axis, index, cube)
    assert len(gaps) == 199 * 4 * 9
    for column in ("dataset_id", "donor_id", "unit_id", "bit_position"):
        assert read(bank_dir / "mask_unit_order.csv")[column].tolist() == ro[column].tolist()
    assert read(bank_dir / "mask_supply.csv").drop(columns="bank").equals(
        read(OLD / "controls" / OLD_BANK / "mask_supply.csv").drop(columns="bank"))
    gap_file = TABLE / f"{name}_all_donor_gaps.csv.gz"
    summary = TABLE / f"{name}_donor_summary.csv"
    write(gap_file, gaps, gz=True)
    write(summary, prior.summarize_donors(gaps))
    qualified = int(attempts.match_pass.sum())
    evidence = [receipt(bank_dir / n) for n in (*DATA_FILES, "bank_receipt.json")]
    evidence += [receipt(gap_file), receipt(summary)]
    payload = {"time_beijing": prior.now(), "bank": name, "seed": seed, "attempts": len(attempts),
               "generated": len(sets), "qualified": qualified, "meets_quota": qualified >= 190,
               "maximum_abs_independent_QC_difference": error, "all_9_donor_masks_confirmed": True,
               "same_signed_list_within_bank": len(sets) - len({prior.signature_key(row) for row in sets}),
               "protocol": receipt(PROTOCOL), "evidence": evidence}
    if label == "B":
        payload["A_receipt"] = receipt(gate_file("A"))
    prior.check_receipts(plan["input_whitelist"])
    save(gate_file(label), payload)
    print("SEALED", name, qualified, "/199, max QC difference", error, flush=True)


def verify():
    plan, ro = check_plan(), prior.roster()
    labels = included_labels()
    assert load(gate_file("B"))["A_receipt"] == receipt(gate_file("A"))
    results = []
    for label in labels:
        name = NAMES[label]
        gate = load(gate_file(label))
        prior.check_receipts(gate["evidence"])
        assert gate["protocol"] == receipt(PROTOCOL) and gate["seed"] == plan["seeds"][label]
        with TemporaryDirectory(prefix=f"replay_{label}_", dir=CHECK) as tmp:
            stage = Path(tmp)
            configured_sampler(stage)["bank"](ro, name, gate["seed"])
            for filename in DATA_FILES:
                ref = receipt(TASK / "controls" / name / filename)
                got = receipt(stage / "controls" / name / filename)
                assert ref["bytes"] == got["bytes"] and ref["sha256"] == got["sha256"], filename
        results.append({"bank": name, "replayed_lists": 199, "byte_identical": list(DATA_FILES)})
    review = load(CHECK / "distribution_review.json")
    assert review["labels"] == labels and review["protocol"] == receipt(PROTOCOL)
    prior.check_receipts(review["evidence"] + plan["input_whitelist"])
    save(CHECK / "verification.json", {
        "time_beijing": prior.now(), "status": "PASS_SAME_SEED_AND_FROZEN_INPUT_CHECKS",
        "replays": results, "additional_random_draws": 0, "review_evidence_hashes_confirmed": True,
        "sources_unchanged": True, "new_scientific_effect_estimates": 0,
        "verified_protocol": receipt(PROTOCOL), "review_summary": receipt(CHECK / "distribution_review.json"),
        "read_guard": "Only listed prior files were readable; all original project inputs were read-only.",
    })
    print("VERIFIED", labels, len(labels) * 199, "lists", flush=True)


if __name__ == "__main__":
    stage = sys.argv[1]
    stages = {"freeze": freeze, "first": lambda: produce("A"), "second": lambda: produce("B"), "verify": verify}
    try:
        stages[stage]()
    except Exception as exc:
        CHECK.mkdir(parents=True, exist_ok=True)
        save(CHECK / f"{stage}_error_{prior.now().replace(':', '-')}.json",
             {"stage": stage, "time_beijing": prior.now(), "error": repr(exc)})
        raise
