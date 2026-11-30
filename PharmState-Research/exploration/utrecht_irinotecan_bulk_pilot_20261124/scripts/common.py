"""Shared paths, versioned source checks, and local CSV/JSON writers."""

import csv
import hashlib
import json
import os
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

TASK = Path(__file__).resolve().parents[1]
EXPL = TASK.parent
REPAIR = EXPL.parent
PROJECT = REPAIR.parent
sys.path.insert(0, str(REPAIR / "scripts"))
from source_paths import current_source_path
R1 = EXPL / "group_round1_iri_drug_response_20261123"
R3 = EXPL / "group_round3_utrecht_auc_20261123"
R4 = EXPL / "group_round4_utrecht_design_20261123"
TAB = TASK / "tables"
AUD = TASK / "audit"
FIG = TASK / "figures"
for directory in (TAB, AUD, FIG):
    directory.mkdir(exist_ok=True)
VERSION = "GSE64392_rank_v1_20261124"
PANEL = ["cycle164", "sig20898_up", "sig20898_down"]
EXPECTED = dict(zip(PANEL, (158, 238, 228)))
MATRIX = R1 / "sources/geo/GSE64392_series_matrix.txt.gz"
S2 = R3 / "sources/biostudies_S2.xlsx"
CHIP = R1 / "sources/annotation/hugene20sttranscriptcluster.sqlite"
ORG = Path(
    os.environ.get(
        "PDO_ORGDB", "D:/Env/R-4.4.0/library/org.Hs.eg.db/extdata/org.Hs.eg.sqlite"
    )
)
FROZEN_MAP = R1 / "tables/primary_gene_coverage.csv"


def sha(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def pathkey(p):
    p = Path(p).resolve()
    return (
        p.relative_to(PROJECT).as_posix() if p.is_relative_to(PROJECT) else p.as_posix()
    )


def stamp():
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def getj(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def putj(p, value):
    p.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def readcsv(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def putcsv(p, rows):
    if not rows:
        raise ValueError(f"No rows for {p.name}")
    with p.open("w", encoding="utf-8-sig", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def locks():
    p = TASK / "protocol.json"
    assert sha(p) == (TASK / "protocol.sha256").read_text(encoding="ascii").strip()
    return getj(p)


def check_inputs(*keys):
    cfg = locks()
    for key in keys:
        s = cfg["inputs"][key]
        p = ORG if key == "org_db" else PROJECT / current_source_path(s["path"])
        if sha(p) != s["sha256"]:
            raise ValueError(f"Source differs from freeze: {key}")
    return cfg


def approved_scope():
    receipt = getj(AUD / "scientific_scope.json")
    return receipt.get("decision") == "APPROVED_UTRECHT_EXPLORATORY" and bool(
        receipt.get("decision_source")
    )


def donor_order(d):
    return int(d.removeprefix("P"))
