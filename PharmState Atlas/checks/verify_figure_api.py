"""Check the live local figure API against immutable manuscript CSV rows."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
BASE = "http://127.0.0.1:4177/api/figures"
MANIFEST = json.loads((ROOT / "figures/manifest.json").read_text(encoding="utf-8"))


def fetch(suffix=""):
    with urlopen(BASE + suffix, timeout=8) as response:
        return response.read()


def check_values(panel, raw, point):
    study = raw.get("dataset_id", "GSE294559")
    expected_slug = "krieger" if study == "Krieger2021_PDAC" else study.lower()
    assert point["studySlug"] == expected_slug
    if panel == "1B":
        assert point["donor"] is None
        assert point["setId"] == raw["set_id"] and point["kind"] == raw["kind"]
        assert point["donors"] == [d.split("::")[-1] for d in raw["donors"].split("|") if d]
    else:
        assert point["donor"] == (raw.get("donor") or raw["donor_id"].split("::")[-1])
    if panel in {"1A", "1B"}:
        assert point["plotted"] == (raw["plotted"] == "yes")
    if panel == "2":
        assert point["plotted"] == (raw["status"] == "ESTIMABLE_ACTUAL")
        assert point["method"] == {"ucell_signed": "UCell", "bcs": "Beyondcell"}[raw["method"]]
        assert point["modelStatus"] == raw["model_status"]
    prefix = "real_" if raw.get("kind") == "real" else "control_"
    fields = {
        "1A": {"value": "effect164", "highN": "S", "lowN": "R", "fitUnits": "n_fit_units"},
        "1B": {"value": "plotted_value", "highN": prefix+"S", "lowN": prefix+"R",
               "donorN": "n_paired_donors", "unitN": "n_paired_units"},
        "1C": {"rna": "same_RNA_M2", "atac": "same_ATAC_Z_M2", "highN": "S", "lowN": "R"},
        "2": {"highEvents": "events_S", "lowEvents": "events_R", "highN": "n_S", "lowN": "n_R",
              "highPct": "S_fraction", "lowPct": "R_fraction", "differencePP": "difference_pp"},
    }[panel]
    for key, column in fields.items():
        text = raw[column]
        if not text:
            assert point[key] is None, (panel, point["sourceRow"], key)
        else:
            expected = float(text) * (100 if key in {"highPct", "lowPct"} else 1)
            assert math.isclose(point[key], expected, rel_tol=1e-15, abs_tol=0), (panel, point["sourceRow"], key)
    if raw.get("source_file"):
        assert (point["upstreamFile"], point["upstreamLine"]) == (raw["source_file"], int(raw["source_line"]))


def main():
    overview = json.loads(fetch())
    assert overview["releaseId"] == MANIFEST["release_id"]
    groups = {p["id"]: p["studies"] for p in overview["panels"]}
    assert groups.keys() == MANIFEST["sources"].keys()
    for panel, frozen in MANIFEST["sources"].items():
        target = "/" + panel
        data = json.loads(fetch(target))
        blob = fetch(target + "/source.csv")
        assert hashlib.sha256(blob).hexdigest() == data["source"]["sha256"] == frozen["sha256"]
        assert data["source"]["path"] == frozen["source_path"]
        rows = list(csv.DictReader(io.StringIO(blob.decode("utf-8-sig"), newline="")))
        assert len(rows) == data["source"]["rowCount"] == len(data["rows"]) == frozen["row_count"]
        for line, (raw, point) in enumerate(zip(rows, data["rows"]), 2):
            assert line == point["sourceRow"]
            check_values(panel, raw, point)
        assert groups[panel] == data["studies"]
        for slug in groups[panel]:
            filtered = json.loads(fetch(target + "?study=" + slug))
            assert filtered["studies"] == groups[panel]
            assert filtered["rows"] == [p for p in data["rows"] if p["studySlug"] == slug]
        assert not json.loads(fetch(target + "?study=gse64392"))["rows"]
        print(f"Panel {panel}: {len(rows)} traced rows, {len(groups[panel])} study filters verified")


if __name__ == "__main__":
    main()

