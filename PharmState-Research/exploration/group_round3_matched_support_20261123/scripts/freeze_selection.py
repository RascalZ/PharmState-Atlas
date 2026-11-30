"""Reserve the first three generated controls in each sealed bank without reading any scores."""

import csv
from datetime import datetime, timedelta, timezone
import hashlib
import json
from pathlib import Path

TASK = Path(__file__).resolve().parents[1]
ROUND2 = TASK.parent / "group_round2_matched_control_20261123"
OLDER = TASK.parent / "r3_irinotecan_matched_signature_controls_20261123"
PROJECT = TASK.parents[2]
SELECTED = TASK / "inputs/selected_six.json"
FREEZE = TASK / "selection_freeze.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".writing")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def freeze():
    if FREEZE.exists():
        state = read(FREEZE)
        assert state["selected_json_sha256"] == sha(SELECTED)
        print("SELECTION_ALREADY_SEALED", state["row_ids"])
        return
    assert not (TASK / "scores").exists() and not (TASK / "tables").exists()
    assert read(ROUND2 / "checks/verification.json")["status"] == "PASS_SAME_SEED_AND_FROZEN_INPUT_CHECKS"
    source = {}
    chosen = []
    first_ids = ["C001", "C002", "C003"]
    for bank in ("A", "B"):
        bank_name = f"crc_donor_detection_{bank}"
        lists = ROUND2 / "controls" / bank_name / "all_sets.json"
        gate = read(ROUND2 / "checks" / f"bank_{bank}_gate.json")
        ref, = [r for r in gate["evidence"] if r["path"] == lists.relative_to(PROJECT).as_posix()]
        assert sha(lists) == ref["sha256"]
        source[bank] = ref
        all_rows = read(lists)
        assert [r["id"] for r in all_rows] == [f"C{i:03d}" for i in range(1, 200)]
        for row in all_rows[:3]:
            chosen.append({"id": f"{bank}_{row['id']}", "bank": bank, "source_bank": bank_name,
                           "source_id": row["id"], "ordinal": first_ids.index(row["id"]) + 1,
                           "up": row["up"], "down": row["down"]})
    assert all(len(r["up"]) == len(r["down"]) == 250 and len(set(r["up"] + r["down"])) == 500 for r in chosen)
    roster = OLDER / "controls/study_GSE294559/mask_unit_order.csv"
    with roster.open(encoding="utf-8-sig", newline="") as stream:
        units = list(csv.DictReader(stream))
    assert [r["unit_id"] for r in units] == [f"GSE294559_P{i:03d}" for i in range(1, 10)]
    assert len({r["donor_id"] for r in units}) == 9
    dump(SELECTED, chosen)
    dump(FREEZE, {"frozen_at_beijing": datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
                  "scope": "First three by original generation order in each bank for all nine CRC donors.",
                  "source_bank_files": source, "row_ids": [r["id"] for r in chosen],
                  "original_ids_per_bank": first_ids, "selected_json_sha256": sha(SELECTED),
                  "roster_source": roster.relative_to(PROJECT).as_posix(), "roster_sha256": sha(roster),
                  "roster": units, "comparison_cells_not_selected_by_score": True,
                  "new_controls": 6, "registered_donors": 9, "expected_donor_control_rows": 54,
                  "replacements": 0, "outcome_effect_ranking_access": False,
                  "freeze_script_sha256": sha(Path(__file__).resolve())})
    print("SELECTION_SEALED", [r["id"] for r in chosen], "9 donors, 54 planned evaluations")


if __name__ == "__main__":
    freeze()
