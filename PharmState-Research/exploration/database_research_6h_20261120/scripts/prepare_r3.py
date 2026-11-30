"""Join the frozen depth/cycle axis to the old 5-FU labels without scoring."""
from common import *


def label_columns(path, dataset_id):
    df = read(path, dtype={"cell_id": str})
    df = df[df.signature_id.eq(FU)]
    if dataset_id != PDAC:
        return df.set_index("cell_id", verify_integrity=True)
    df = df[df.tail_fraction.eq(0.25)]
    frames = []
    for method in METHODS:
        one = df[df.method.eq(method)].set_index("cell_id", verify_integrity=True)
        frames.append(one[["continuous_score", "predicted_label"]].rename(
            columns={"continuous_score": method, "predicted_label": method + "_label"}))
    assert set(frames[0].index) == set(frames[1].index)
    return frames[0].join(frames[1], validate="one_to_one")


def main():
    plan = validate_freeze()["r3"]
    log_event("R3", "start", "Reuse original labels and R depth support/design on fixed 5-FU",
              ("statistical-analysis",))
    roster = read(PILOT / "metadata/unit_plan.csv")
    roster = roster[roster.is_main & roster.dataset_id.isin(plan["studies"])]
    assert roster.groupby("dataset_id").size().to_dict() == {PDAC: 12, GBM: 51}
    assert roster.groupby("dataset_id").donor_id.nunique().to_dict() == {PDAC: 12, GBM: 10}
    assert set(roster[roster.dataset_id.eq(GBM)].stratum) == {"GBM173_primary_firstgen"}
    ref_roster_path = REFINE / "metadata/units.csv"
    ref_roster = read(ref_roster_path).set_index("unit_id", verify_integrity=True)
    tech_path = PRIOR / "tables/five_fu_unit_technical.csv"
    tech = read(tech_path).set_index(["unit_id", "method"], verify_integrity=True)
    original_pairs = read(PRIOR / "tables/r3_unit_pairs.csv")
    unit_pairs = original_pairs[original_pairs.signature_id.eq(FU)].set_index("unit_id",
                                                                             verify_integrity=True)
    receipts = read(PILOT / "评分与标签来源清单.csv").set_index("unit_id")
    archived_sources = read(PRIOR / "checks/r3_input_hashes.csv").set_index("path")
    refine = jread(REFINE / "protocol.json")
    frozen = {Path(x["relative_path"]).as_posix(): x["sha256"] for x in refine["frozen_inputs"]}
    audit = SourceAudit()
    audit.pin(ref_roster_path, "archived depth/cycle input roster", frozen["metadata/units.csv"])
    audit.pin(PRIOR / "tables/r3_unit_pairs.csv", "distinct-count and original grouping cross-check")
    baseline = read(PILOT / "tables/unit_effects_all_planned.csv")
    baseline = baseline[baseline.is_main & baseline.signature_id.eq(FU) &
                        baseline.program.eq("cycle_program") & baseline.unit_id.isin(roster.unit_id)]
    baseline = baseline.set_index(["unit_id", "version", "method"], verify_integrity=True)

    rows = []
    prepared = []
    for unit in roster.sort_values(["dataset_id", "unit_id"]).itertuples(index=False):
        uid = unit.unit_id
        ref_unit = ref_roster.loc[uid]
        src = receipts.loc[uid]
        assert unit.n_cells == ref_unit.n_cells and unit.donor_id == ref_unit.donor_id
        assert unit.stratum == ref_unit.stratum
        base = {"unit_id": uid, "dataset_id": unit.dataset_id, "stratum": unit.stratum,
                "donor_id": unit.donor_id, "gsm": unit.gsm, "n_registered_cells": unit.n_cells,
                "signature_id": FU, "signature_source": "CTRP", "program": "cycle_program"}
        have_input = pd.notna(ref_unit.input_file)
        file = INPUT / "r3" / uid / "cells.csv.gz"
        if have_input:
            depth_path = REFINE / ref_unit.input_file
            audit.pin(depth_path, "archived exact depth and both cycle-score columns",
                      frozen[ref_unit.input_file])
            label_path = Path(src.label_path)
            audit.pin(label_path, "original strict 5-FU labels and scores", src.label_sha256)
            audit.pin(label_path, "original strict 5-FU labels and scores",
                      archived_sources.loc[loc(label_path), "sha256"])
            cols = ["cell_id", "unit_id", "donor_id", "n_counts", "D"]
            cols += ["cycle_program__" + v for v in plan["versions"]]
            data = read(depth_path, usecols=cols, dtype={"cell_id": str})
            assert data.unit_id.eq(uid).all() and data.donor_id.eq(unit.donor_id).all()
            assert data.cell_id.is_unique and len(data) == unit.n_cells
            assert (data.n_counts > 0).all() and np.allclose(np.log1p(data.n_counts), data.D,
                                                            atol=1e-12, rtol=0)
            labels = label_columns(label_path, unit.dataset_id)
            assert len(labels) == unit.n_cells and set(labels.index) == set(data.cell_id)
            labels = labels.loc[data.cell_id]
            groups = None
            if unit.dataset_id != PDAC:
                p = label_path.parent / "group_summary.csv"
                audit.pin(p, "pre-serialization label statuses and distinct counts",
                          archived_sources.loc[loc(p), "sha256"])
                groups = read(p).set_index(["signature_id", "method"], verify_integrity=True)
            info = {}
            for method in METHODS:
                values = labels[method].to_numpy()
                lab = labels[method + "_label"].fillna("not_scored")
                original = unit_pairs.loc[uid]
                assert (int(np.isfinite(values).sum()), int(lab.eq("pred_S").sum()),
                        int(lab.eq("pred_R").sum())) == tuple(int(original[method + "_" + k])
                                                             for k in ("finite", "S", "R"))
                assert np.isfinite(values[lab.isin(["pred_S", "pred_R"])]).all()
                distinct = int(original[method + "_distinct"])
                if groups is not None:
                    gp = groups.loc[FU, method]
                    assert int(gp.n_distinct) == distinct
                info[method] = distinct
                data[FU + "__" + method + "__score"] = values
                data[FU + "__" + method + "__label"] = lab.to_numpy()
            prepared.append((file, data))
        else:
            assert pd.isna(src.label_path)
            depth_path = label_path = None
            info = {m: None for m in METHODS}
        for method in METHODS:
            hist = tech.loc[uid, method]
            for v in plan["versions"]:
                old = baseline.loc[uid, v, method]
                if v == VERSIONS[0]:
                    assert old.status == hist.status
                    assert (pd.isna(hist.effect) and pd.isna(old.S_minus_R)) or (
                        abs(hist.effect - old.S_minus_R) < 1e-12)
                rows.append(base | {
                    "method": method, "version": v, "n_distinct_archived": info[method],
                    "archived_m0_effect": old.S_minus_R, "archived_m0_status": old.status,
                    "archived_m0_n_finite": old.n_finite, "archived_m0_n_S": old.n_S,
                    "archived_m0_n_R": old.n_R, "archive_unit_table": loc(tech_path) if v == VERSIONS[0]
                    else loc(PILOT / "tables/unit_effects_all_planned.csv"),
                    "depth_cycle_source": loc(depth_path) if have_input else "",
                    "labels_source": loc(label_path) if have_input else "",
                    "input_file": task_rel(file) if have_input else "",
                })
    audit.save(CHECK / "r3_input_hashes.csv")
    for path, data in prepared:
        path.parent.mkdir(parents=True, exist_ok=True)
        temp = path.with_name("cells.part.csv.gz")
        data.to_csv(temp, compression={"method": "gzip", "mtime": 0}, index=False)
        temp.replace(path)
    write(INPUT / "r3_units.csv", rows)
    print("R3_INPUT_READY", len(roster), len(prepared), len(rows), flush=True)


if __name__ == "__main__":
    main()
