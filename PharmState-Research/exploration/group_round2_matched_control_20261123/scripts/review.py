"""Compare match balance, control memberships and candidate neighborhoods without outcomes."""

from collections import defaultdict
from itertools import combinations_with_replacement
import hashlib
import json
import re

import blind_bank as b
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.stats import rankdata


def digest(row, measured=None):
    genes = [sorted(g for g in row[arm] if measured is None or g in measured) for arm in b.prior.ARMS]
    return hashlib.sha256(json.dumps(genes, ensure_ascii=False, separators=(",", ":")).encode()).hexdigest()


def diversity(crc_banks, historical, measured, axis_index, labels):
    sign_id, mapped_id = defaultdict(list), defaultdict(list)
    for bank, rows in historical.items():
        for row in rows:
            name = f"{bank}/{row['id']}"
            sign_id[digest(row)].append(name)
            mapped_id[digest(row, measured)].append(name)
    new_sign, new_mapped = defaultdict(list), defaultdict(list)
    for label in labels:
        bank = b.NAMES[label]
        for row in crc_banks[bank]:
            name = f"{bank}/{row['id']}"
            new_sign[digest(row)].append(name)
            new_mapped[digest(row, measured)].append(name)
    new_identity_rows = []
    for label in labels:
        bank = b.NAMES[label]
        for row in crc_banks[bank]:
            full, active = digest(row), digest(row, measured)
            new_identity_rows.append({
                "bank": bank, "set_id": row["id"], "full_signed_sha256": full,
                "mapped_signed_sha256": active, "exact_archive_full_matches": "|".join(sign_id.get(full, ())),
                "exact_archive_mapped_matches": "|".join(mapped_id.get(active, ())),
                "n_new_lists_with_same_full_members": len(new_sign[full]),
                "n_new_lists_with_same_mapped_members": len(new_mapped[active]),
            })
    summary, matrices = [], {}
    for bank, sets in crc_banks.items():
        cols = []
        arm_genes = {arm: set() for arm in b.prior.ARMS}
        for row in sets:
            hits = []
            for j, arm in enumerate(b.prior.ARMS):
                arm_genes[arm].update(g for g in row[arm] if g in measured)
                local = [axis_index[g] + j * len(axis_index) for g in row[arm] if g in measured]
                assert len(local) == (246, 244)[j]
                hits.extend(local)
            assert len(set(hits)) == 490
            cols.extend(hits)
        matrices[bank] = csr_matrix((np.ones(len(cols), dtype=np.int32),
            (np.repeat(np.arange(len(sets)), 490), cols)), shape=(len(sets), len(axis_index) * 2))
        summary.append({
            "bank": bank, "planned_draws": len(sets),
            "distinct_full_signed_lists": len({digest(row) for row in sets}),
            "distinct_mapped_signed_lists": len({digest(row, measured) for row in sets}),
            "different_mapped_up_genes": len(arm_genes["up"]),
            "different_mapped_down_genes": len(arm_genes["down"]),
            "different_mapped_genes_any_arm": len(arm_genes["up"] | arm_genes["down"]),
        })
    similarities = []
    for left, right in combinations_with_replacement(crc_banks, 2):
        shared = (matrices[left] @ matrices[right].T).toarray()
        if left == right:
            assert np.all(shared.diagonal() == 490)
            shared = shared[np.triu_indices(len(shared), 1)]
        else:
            shared = shared.ravel()
        jaccard = shared / (980 - shared)
        similarities.append({
            "bank_1": left, "bank_2": right, "n_list_pairs": len(shared),
            "median_shared_signed_mapped_genes": float(np.median(shared)),
            "Jaccard_min": jaccard.min(), "Jaccard_p10": np.quantile(jaccard, .1),
            "Jaccard_median": np.median(jaccard), "Jaccard_p90": np.quantile(jaccard, .9),
            "Jaccard_max": jaccard.max(), "exact_mapped_member_pairs": int((shared == 490).sum()),
        })
    return pd.DataFrame(new_identity_rows), pd.DataFrame(summary), pd.DataFrame(similarities)


def match_summaries(attempts, quality, donors):
    rows = []
    for bank, block in attempts.groupby("bank", sort=False):
        assert len(block) == 199 and block.generated.all()
        q = quality.loc[quality.bank.eq(bank)]
        down = q.loc[q.arm.eq("down") & q.feature.eq("detection")]
        sub = donors.loc[donors.bank.eq(bank) & donors.feature.eq("detection") & donors.arm.eq("down")]
        p7, = sub.loc[sub.unit_id.eq("GSE294559_P007")].itertuples()
        assert len(down) == len(block) and len(sub) == 9
        rows.append({
            "bank": bank, "attempts": len(block), "qualified": int(block.match_pass.sum()),
            "difference_from_190": int(block.match_pass.sum()) - 190,
            "failed_any": int((~block.match_pass).sum()),
            "down_detection_p95_failed": int(down.unit_p95_abs_gap.gt(.03).sum()),
            "down_detection_p95_median": down.unit_p95_abs_gap.median(),
            "down_detection_p95_max": down.unit_p95_abs_gap.max(),
            "median_down_detection_abs_study_mean_gap": (down.mean_control - down.mean_real).abs().median(),
            "any_SMD_failed": q.loc[q.SMD.abs().gt(.10), "set_id"].nunique(),
            "any_KS_failed": q.loc[q.KS.gt(.12), "set_id"].nunique(),
            "any_expression_p95_failed": q.loc[q.feature.eq("mean_logCP10k") & q.unit_p95_abs_gap.gt(.05), "set_id"].nunique(),
            "up_detection_p95_failed": q.loc[q.arm.eq("up") & q.feature.eq("detection") & q.unit_p95_abs_gap.gt(.03), "set_id"].nunique(),
            "donors_assay_mapped": sub.donor_id.nunique(),
            "P007_down_detection_median_signed_gap": p7.median_signed_gap,
            "P007_down_detection_local_above_003": int(p7.n_local_abs_gap_above_limit),
            "P007_down_detection_median_control": p7.template_arm_mean + p7.median_signed_gap,
            "other_eight_down_detection_local_above_003_of_1592": int(sub.loc[
                ~sub.unit_id.eq("GSE294559_P007"), "n_local_abs_gap_above_limit"].sum()),
        })
    return pd.DataFrame(rows)


def eligible_gene(gene, frozen, index, excluded):
    base_name = re.sub(r"\.\d+$", "", gene)
    if gene in excluded or gene.startswith("__") or base_name in excluded:
        return False
    return base_name == gene or base_name not in index or gene in frozen["genes_off"]


def inspect_neighborhoods(frozen, ro, axis, index, cube, new_banks):
    slots, measured_slots, old_neighbors, n_pool, n_off = b.prior.candidate_neighbors(frozen, ro, axis, index, cube)
    template = frozen["real"]()
    excluded = set(template["up"] + template["down"]) | set(frozen["outcomes"]())
    measured = np.isfinite(cube[:, 0, 0])
    keep = np.array([eligible_gene(g, frozen, index, excluded) for g in axis])
    pool = np.flatnonzero(measured & keep)
    off_axis = {g for g, ok, observed in zip(axis, keep, measured)
                if ok and not observed and g in frozen["genes_off"]}
    assert (len(pool), len(off_axis)) == (n_pool, n_off) == (35937, 37787)
    features = frozen["study_features"](ro, cube)[0][b.STUDY]
    base = np.zeros((len(axis), 4))
    for j in range(2):
        x = features[measured, j]
        base[measured, 2 * j] = (x - x.mean()) / x.std()
        base[measured, 2 * j + 1] = .5 * (rankdata(x, method="average") / len(x) - .5)
    augmented = b.euclidean_coordinates(base, cube)
    positions = np.flatnonzero(measured_slots)
    source = slots[positions]
    k = len(source) + 32
    dist, query = cKDTree(augmented[pool]).query(augmented[source], k=k)
    nearest = [pool[row][np.lexsort((pool[row], d))] for row, d in zip(query, dist)]

    # Direct distances use uncentered standardized residuals: subtracting a common
    # gene-axis mean cancels in pair differences. Compare the nearest 24 distances
    # to a direct search over all 35,937 candidates, including tie distances.
    detection = cube[measured, :, 1]
    residual = detection - detection.mean(axis=1)[:, None]
    sd = np.sqrt((np.square(residual - residual.mean(axis=0)).sum(axis=0)) / len(residual))
    z = np.zeros((len(axis), 9))
    z[measured] = residual / sd
    max_error = 0.0
    for start in range(0, len(source), 16):
        segment = source[start:start + 16]
        direct = cdist(base[segment], base[pool], metric="sqeuclidean")
        direct += cdist(z[segment], z[pool], metric="sqeuclidean") / 9
        expected = np.sort(np.partition(direct, 23, axis=1)[:, :24], axis=1)
        observed = np.square(dist[start:start + len(segment), :24])
        error = np.max(np.abs(expected - observed))
        assert np.allclose(expected, observed, atol=1e-12, rtol=1e-12)
        max_error = max(max_error, float(error))

    rows = []
    for pos, target, older, newer in zip(positions, source, old_neighbors, nearest):
        old24, new24 = older[:24], newer[:24]
        rows.append({
            "arm": b.prior.ARMS[pos // 250], "slot": int(pos % 250 + 1), "template_gene": axis[target],
            "n_shared_initial_24": len(set(old24) & set(new24)),
            "original_24_mean_abs_avg_expression_gap": np.mean(abs(features[old24, 0] - features[target, 0])),
            "new_24_mean_abs_avg_expression_gap": np.mean(abs(features[new24, 0] - features[target, 0])),
            "original_24_RMS_donor_z_gap": np.sqrt(np.mean((z[old24] - z[target]) ** 2)),
            "new_24_RMS_donor_z_gap": np.sqrt(np.mean((z[new24] - z[target]) ** 2)),
            "original_initial_24_genes": "|".join(axis[i] for i in old24),
            "new_initial_24_genes": "|".join(axis[i] for i in new24),
        })
    slots_table = pd.DataFrame(rows)
    position_order = sorted(range(500), key=lambda i: (
        n_pool if measured_slots[i] else n_off, -np.linalg.norm(base[slots[i]]), axis[slots[i]]))
    neighbor_names = {pos: [axis[j] for j in row] for pos, row in zip(positions, nearest)}
    name_to_rank = {pos: {gene: i for i, gene in enumerate(names)} for pos, names in neighbor_names.items()}
    for sets in new_banks.values():
        for record in sets:
            used = set()
            chosen = record["up"] + record["down"]
            for pos in position_order:
                hit = chosen[pos]
                assert hit not in used
                if measured_slots[pos]:
                    rank = name_to_rank[pos][hit]
                    n_available_before = sum(g not in used for g in neighbor_names[pos][:rank])
                    assert n_available_before < 24, (record["id"], pos, rank, n_available_before)
                else:
                    assert hit in off_axis
                used.add(hit)
    scales = pd.DataFrame({"donor_id": ro.donor_id, "unit_id": ro.unit_id,
        "n_measured_features_for_scaling": len(residual), "mean_gene_level_donor_deviation": residual.mean(axis=0),
        "population_sd_gene_level_donor_deviation": sd, "squared_weight_on_donor_z_scale": 1 / 9})
    stats = {
        "original_and_modified_measured_slots": len(source),
        "candidate_pool_measured_and_off_axis": [n_pool, n_off], "first_24_distance_max_absolute_error": max_error,
        "all_actual_list_slot_choices_checked": sum(map(len, new_banks.values())) * 500,
        "measured_choices_checked_as_available_top24": sum(map(len, new_banks.values())) * len(source),
        "median_common_of_24": float(slots_table.n_shared_initial_24.median()),
        "slots_no_common_of_24": int(slots_table.n_shared_initial_24.eq(0).sum()),
        "slots_sharing_all_24": int(slots_table.n_shared_initial_24.eq(24).sum()),
        "initial_24_donor_z_RMS_median_across_slots_original": float(slots_table.original_24_RMS_donor_z_gap.median()),
        "initial_24_donor_z_RMS_median_across_slots_new": float(slots_table.new_24_RMS_donor_z_gap.median()),
        "initial_24_mean_expression_gap_median_across_slots_original": float(slots_table.original_24_mean_abs_avg_expression_gap.median()),
        "initial_24_mean_expression_gap_median_across_slots_new": float(slots_table.new_24_mean_abs_avg_expression_gap.median()),
    }
    return slots_table, scales, stats


def main():
    plan = b.check_plan()
    labels = b.included_labels()
    old_sets = {name: b.load(b.OLD / "controls" / name / "all_sets.json")
                for name in b.prior.ARCHIVE_BANKS}
    old_sets[b.PRIOR_BANK] = b.load(b.FIRST / "controls" / b.PRIOR_BANK / "all_sets.json")
    new_sets = {}
    attempts = [b.read(b.FIRST / "tables/all_match_attempts.csv")]
    donor_blocks = [b.read(b.FIRST / "tables/donor_balance_summary.csv")]
    quality_blocks = [b.read(b.OLD / "controls" / b.OLD_BANK / "arm_quality.csv"),
                      b.read(b.FIRST / "controls" / b.PRIOR_BANK / "arm_quality.csv")]
    for label in labels:
        gate = b.load(b.gate_file(label))
        b.prior.check_receipts(gate["evidence"])
        name = b.NAMES[label]
        folder = b.TASK / "controls" / name
        new_sets[name] = b.load(folder / "all_sets.json")
        attempts.append(b.read(folder / "attempts.csv"))
        quality_blocks.append(b.read(folder / "arm_quality.csv"))
        donor_blocks.append(b.read(b.TABLE / f"{name}_donor_summary.csv"))
    donors = pd.concat(donor_blocks, ignore_index=True)
    attempts = pd.concat(attempts, ignore_index=True)
    quality = pd.concat(quality_blocks, ignore_index=True)
    decision = match_summaries(attempts, quality, donors)
    ro, frozen = b.prior.roster(), b.configured_sampler(b.TASK)
    axis, index, cube = frozen["profiles"](ro)
    slots, scales, neighborhood = inspect_neighborhoods(frozen, ro, axis, index, cube, new_sets)
    measured = {axis[i] for i in np.flatnonzero(np.isfinite(cube[:, 0, 0]))}
    crc_sets = {name: old_sets[name] for name in (b.OLD_BANK, b.PRIOR_BANK)} | new_sets
    identities, diverse, jaccard = diversity(crc_sets, old_sets, measured, index, labels)
    by_reason = attempts.assign(reason=attempts.reason.fillna("PASS")).groupby(
        ["bank", "reason"], sort=False).agg(n_attempts=("set_id", "size"),
            set_ids=("set_id", lambda s: "|".join(s))).reset_index()
    results = {
        "all_match_attempts.csv": attempts, "all_matching_statistics.csv": quality,
        "bank_gate_comparison.csv": decision, "all_bank_donor_summary.csv": donors,
        "all_reason_counts.csv": by_reason, "new_list_identity.csv": identities,
        "bank_diversity.csv": diverse, "bank_pair_signed_jaccard.csv": jaccard,
        "candidate_neighborhood_overlap.csv": slots, "donor_coordinate_scales.csv": scales,
    }
    for name, frame in results.items():
        b.write(b.TABLE / name, frame)
    status = ("REPEATED_MATCH_QUOTA_IN_CRC" if len(labels) == 2 and b.load(b.gate_file("B"))["meets_quota"]
              else "HOLD_MATCH_QUOTA")
    b.prior.check_receipts(plan["input_whitelist"])
    b.save(b.CHECK / "distribution_review.json", {
        "time_beijing": b.prior.now(), "labels": labels, "diagnostic_status": status,
        "scope": "CRC gene-level matching feasibility only", "protocol": b.receipt(b.PROTOCOL),
        "old_archive_lists_compared_for_identity": sum(map(len, old_sets.values())),
        "exact_full_archive_repeat_rows": int(identities.exact_archive_full_matches.ne("").sum()),
        "exact_mapped_archive_repeat_rows": int(identities.exact_archive_mapped_matches.ne("").sum()),
        "new_full_repeat_rows": int(identities.n_new_lists_with_same_full_members.gt(1).sum()),
        "new_mapped_repeat_rows": int(identities.n_new_lists_with_same_mapped_members.gt(1).sum()),
        "neighborhood_check": neighborhood,
        "prior_project_read_paths": sorted(p.relative_to(b.PROJECT).as_posix() for p in b.READ_PATHS),
        "evidence": [b.receipt(b.TABLE / name) for name in results],
    })
    print(decision.to_string(index=False), flush=True)
    print(jaccard[["bank_1", "bank_2", "Jaccard_median"]].to_string(index=False), flush=True)
    print(status, neighborhood, flush=True)


if __name__ == "__main__":
    main()
