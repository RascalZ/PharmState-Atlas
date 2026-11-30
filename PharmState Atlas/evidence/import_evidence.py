"""Import and verify the frozen supplementary evidence for the local manuscript database."""
import argparse
import csv
import hashlib
import io
import json
import math
import sys
from collections import Counter
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "database"))
from instance import DATA, open_connection

RELEASE = "r1-table1-20261124-s6"
EXPECTED = {"krieger-scores": ("krieger", 132), "krieger-response": ("krieger", 72),
            "utrecht-response": ("gse64392", 60), "signature-definitions": ("krieger", 11)}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def original_path(recorded_path):
    path = Path(recorded_path)
    if path.parts[0] == "ODRP修正_20261104":
        path = Path("PharmState-Research", *path.parts[1:])
    return HERE.parents[1] / path


def validate_records(csv_rows, definitions):
    signatures = {row["signature_id"]: row for row in definitions}
    require(len(signatures) == 11, "Expected eleven distinct source-specific signatures")
    for row in definitions:
        for arm in ("up", "down"):
            genes = row[arm]
            require(isinstance(genes, list) and len(genes) == len(set(genes)) == 250
                    and all(isinstance(gene, str) and gene.strip() for gene in genes), "Unexpected signature arm")
        require(not set(row["up"]).intersection(row["down"]), "Overlapping signature arms")
    primary = [row["measured_drug"] for row in definitions if row["primary_for_drug"]]
    require(len(primary) == len(set(primary)) == 6, "Expected one primary signature per measured drug")

    scores = csv_rows["krieger-scores"]
    primary_pairs = set()
    score_keys = set()
    for row in scores:
        model, signature = row["pdo_id"], signatures[row["signature_id"]]
        key = (model, row["signature_id"])
        require(key not in score_keys, "Duplicate PDO/signature pair")
        score_keys.add(key)
        require((row["drug"], row["study"], row["primary_signature"]) ==
                (signature["measured_drug"], signature["study"], str(signature["primary_for_drug"])),
                "Conflicting signature source identity or primary flag")
        if signature["primary_for_drug"]:
            primary_pairs.add((model, row["drug"]))
        n, eligible = int(row["n_cells"]), int(row["n_eligible"])
        require(0 < eligible <= n and math.isclose(eligible / n, float(row["eligible_fraction"])),
                "Score denominator mismatch")
        require(all(math.isfinite(float(row[field])) for field in ("ucell_signed", "bcs")), "Invalid score")
    require(len({model for model, _ in score_keys}) == 12 and len(primary_pairs) == 72, "Unexpected PDO coverage")

    responses = csv_rows["krieger-response"]
    require({(r["pdo_id"], r["drug"]) for r in responses} == primary_pairs, "Measured PDO/drug pairs mismatch")
    for row in responses:
        censored = row["LD50_nM_source"].startswith(">")
        require(str(censored) == row["LD50_right_censored"], "Inconsistent LD50 censoring flag")
        require(Decimal(row["LD50_nM_source"].removeprefix(">")) == Decimal(row["LD50_nM_value_or_lower_bound"]),
                "Inconsistent LD50 lower bound or measurement")
        require(row["exposure_hours"] == "72" and row["source_table"] == "Supplementary Table 6"
                and 12 <= int(row["source_pdf_page"]) <= 15, "Krieger endpoint provenance mismatch")
        require(all(math.isfinite(float(row[field])) for field in ("death_AUC", "proliferation_inhibition_AUC")),
                "Nonfinite measured endpoint")

    utrecht = csv_rows["utrecht-response"]
    identities = {(r["pdo"], r["gsm"], r["donor"]) for r in utrecht}
    require(len(identities) == len({r["pdo"] for r in utrecht}) == len({r["gsm"] for r in utrecht}) == 19
            and len({r["donor"] for r in utrecht}) == 18, "Utrecht line/donor mismatch")
    repeats = Counter(r["pdo"] for r in utrecht)
    require(min(repeats.values()) == 2 and max(repeats.values()) == 6, "Unexpected Utrecht repeat counts")
    require(len({int(r["s2b_row"]) for r in utrecht}) == 60, "Duplicate S2b row")
    for row in utrecht:
        require(row["days"] == "6" and row["drug_id"] == "1088" and int(row["s2b_row"]) > 1
                and math.isfinite(float(row["published_AUC"])), "Utrecht parent-drug AUC definition mismatch")


def load(verify_originals):
    manifest = json.loads((HERE / "manifest.json").read_text(encoding="utf-8"))
    require((manifest["release_id"], manifest["publication_status"]) == (RELEASE, "local_preview"),
            "Unexpected evidence release")
    require(set(manifest["sources"]) == EXPECTED.keys(), "Unexpected source inventory")
    sources, records, csv_rows, definitions = [], [], {}, []
    for key, item in sorted(manifest["sources"].items()):
        require((item["study_slug"], item["row_count"]) == EXPECTED[key], "Unexpected release scope")
        data = (HERE / "sources" / item["filename"]).read_bytes()
        require(digest(data) == item["sha256"], "Frozen hash mismatch: " + key)
        if verify_originals:
            require(data == original_path(item["source_path"]).read_bytes(), "Original has changed: " + key)
        sources.append((key, item["source_path"], item["sha256"], item["row_count"]))
        if key == "signature-definitions":
            definitions = json.loads(data)
            require(isinstance(definitions, list) and len(definitions) == item["row_count"], "Invalid signature list")
            continue
        reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""))
        rows = []
        for row in reader:
            require(None not in row and None not in row.values(), "Malformed CSV row: " + key)
            rows.append(row)
            records.append((key, item["study_slug"], reader.line_num, row))
        require(len(rows) == item["row_count"] and reader.line_num == len(rows) + 1, "Source line mismatch: " + key)
        csv_rows[key] = rows
    validate_records(csv_rows, definitions)
    if verify_originals:
        merged_path = original_path(manifest["sources"]["krieger-response"]["crosscheck"])
        with merged_path.open(encoding="utf-8-sig", newline="") as stream:
            merged = {(r["pdo_id"], r["drug"]): r for r in csv.DictReader(stream)}
        require(len(merged) == 72, "Unexpected number of cross-check pairs")
        for row in csv_rows["krieger-response"]:
            other = merged[(row["pdo_id"], row["drug"])]
            require(all(other[k] == v for k, v in row.items()), "Published six-drug pairing mismatch")
    return sources, records, sorted((r["signature_id"], r) for r in definitions)


def stored(cur, columns, table, order, decode_payload=False):
    cur.execute(f"SELECT {columns} FROM {table} WHERE release_id=%s ORDER BY {order}", (RELEASE,))
    if decode_payload:
        return [(*row[:-1], json.loads(row[-1])) for row in cur.fetchall()]
    return list(cur.fetchall())


def check_release(cur):
    cur.execute("SELECT publication_status FROM catalog_release WHERE release_id=%s", (RELEASE,))
    require(cur.fetchone() == ("local_preview",), "Evidence import is restricted to the local preview release")


def run(check_only, verify_originals):
    sources, records, definitions = load(verify_originals)
    role = "reader" if check_only else "writer"
    with open_connection(role) as db, db.cursor() as cur:
        cur.execute("SELECT DATABASE(),@@port,@@datadir,CURRENT_USER()")
        name, port, directory, user = cur.fetchone()
        require((name, port, Path(directory).resolve(), user) ==
                ("lumen_atlas", 3317, DATA.resolve(), f"lumen_{role}@127.0.0.1"), "Unexpected database instance")
        check_release(cur)
        if not check_only:
            cur.execute("SELECT GET_LOCK('lumen_atlas_evidence_import',2)")
            require(cur.fetchone() == (1,), "Another evidence import holds the lock")
            for statement in (HERE / "schema.sql").read_text(encoding="utf-8").split(";"):
                if statement.strip():
                    cur.execute(statement)
        db.begin()
        try:
            check_release(cur)
            cur.execute("SELECT COUNT(*) FROM evidence_source WHERE release_id=%s", (RELEASE,))
            if cur.fetchone()[0] == 0 and not check_only:
                cur.executemany("INSERT INTO evidence_source (release_id,source_key,source_path,sha256,row_count) "
                                "VALUES (%s,%s,%s,%s,%s)", [(RELEASE, *src) for src in sources])
                cur.executemany("INSERT INTO evidence_record (release_id,source_key,study_slug,source_row,payload) "
                                "VALUES (%s,%s,%s,%s,%s)", [(RELEASE, key, study, line, json.dumps(payload))
                                                            for key, study, line, payload in records])
                cur.executemany("INSERT INTO evidence_signature (release_id,signature_id,payload) VALUES (%s,%s,%s)",
                                [(RELEASE, key, json.dumps(payload)) for key, payload in definitions])
            require(stored(cur, "source_key,source_path,sha256,row_count", "evidence_source", "source_key") == sources,
                    "Stored source inventory differs from the frozen release")
            require(stored(cur, "source_key,study_slug,source_row,payload", "evidence_record", "source_key,source_row", True)
                    == records, "Stored evidence differs from CSV records")
            require(stored(cur, "signature_id,payload", "evidence_signature", "signature_id", True) == definitions,
                    "Stored signature definitions differ from the frozen gene lists")
            db.commit()
        except Exception:
            db.rollback()
            raise
    print(f"Verified {len(records)} evidence records and {len(definitions)} signature definitions for {RELEASE}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true", help="Verify stored records using the read-only account")
    parser.add_argument("--verify-originals", action="store_true", help="Compare the snapshots with their project sources")
    args = parser.parse_args()
    run(args.check_only, args.verify_originals)
