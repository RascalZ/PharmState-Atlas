"""Install the frozen paper Table 1 catalog into the dedicated local Lumen Atlas DB."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re

import pymysql


ROOT = Path(__file__).resolve().parent
EDITION = "r1-table1-20261124-s6"
RELEASE_FIELDS = (
    "release_id", "label", "manuscript_ref", "manuscript_sha256",
    "snapshot_sha256", "checked_on", "publication_status",
)
STUDY_FIELDS = (
    "slug", "study_code", "title_zh", "title_en", "cancer_code", "cancer_label",
    "model_code", "model_label", "platform_label", "registered_donors",
    "registered_units", "scope_summary", "comparison_summary", "context_note",
    "eligibility_code", "source_name", "source_url", "source_line",
    "paper_order", "release_id",
)


def load_snapshot(path):
    payload = path.read_bytes()
    snapshot = json.loads(payload)
    release, studies = snapshot["release"], snapshot["studies"]
    release["snapshot_sha256"] = hashlib.sha256(payload).hexdigest()
    edition = release["release_id"]
    if not re.fullmatch(r"[a-z0-9][a-z0-9._-]{0,63}", edition):
        raise ValueError("Invalid catalog edition identifier")
    if release["publication_status"] != "local_preview":
        raise ValueError("This loader imports local preview editions")
    if edition == EDITION and len(studies) != 11:
        raise ValueError("The 2026-11-24 Table 1 edition contains 11 records")
    if not studies or any(len({s[key].lower() for s in studies}) != len(studies)
                          for key in ("slug", "study_code")):
        raise ValueError("Each edition requires distinct slugs and study codes")
    for order, study in enumerate(studies, start=1):
        if study["release_id"] != edition or study["paper_order"] != order:
            raise ValueError("Invalid edition or paper order")
        if set(study) != set(STUDY_FIELDS):
            raise ValueError("Unexpected or missing study fields")
    return release, studies


def store_rows(cur, table, fields, rows):
    # Table and column names are constants defined by this module.
    columns = ", ".join(fields)
    placeholders = ", ".join(["%s"] * len(fields))
    updates = ", ".join(f"{field} = incoming.{field}" for field in fields[1:])
    sql = (
        f"INSERT INTO {table} ({columns}) VALUES ({placeholders}) AS incoming "
        f"ON DUPLICATE KEY UPDATE {updates}"
    )
    cur.executemany(sql, [tuple(row[field] for field in fields) for row in rows])


def ensure_release_scoped_keys(cur):
    cur.execute(
        "SELECT column_name FROM information_schema.statistics "
        "WHERE table_schema=DATABASE() AND table_name='catalog_study' "
        "AND index_name='PRIMARY' ORDER BY seq_in_index"
    )
    primary = [row[0] for row in cur.fetchall()]
    if primary == ["release_id", "slug"]:
        return
    if primary != ["slug"]:
        raise ValueError("Unrecognized catalog primary key")
    ordered_rows = ("SELECT " + ", ".join(STUDY_FIELDS)
                    + " FROM catalog_study ORDER BY release_id, slug")
    cur.execute(ordered_rows)
    before = cur.fetchall()
    migration = ROOT / "migrations" / "001_release_scoped_keys.sql"
    cur.execute(migration.read_text(encoding="utf-8"))
    cur.execute(ordered_rows)
    if before != cur.fetchall():
        raise RuntimeError("Migration did not preserve all study rows")
    print(f"Verified release-key migration retained {len(before)} complete study records")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, default=ROOT / f"{EDITION}.json")
    release, studies = load_snapshot(parser.parse_args().snapshot)
    edition = release["release_id"]
    private = Path(os.environ["LOCALAPPDATA"]) / "LumenAtlas" / "mysql"
    conn = json.loads((private / "writer.json").read_text(encoding="utf-8-sig"))
    if (conn["host"], conn["port"], conn["database"]) != ("127.0.0.1", 3317, "lumen_atlas"):
        raise ValueError("Expected the dedicated Lumen Atlas loopback database")
    with pymysql.connect(
        host=conn["host"], port=conn["port"], database=conn["database"],
        user=conn["user"], password=conn["password"], charset="utf8mb4",
        ssl={"ca": str(private / "data" / "ca.pem"), "check_hostname": False},
        connect_timeout=5, read_timeout=15, write_timeout=15, autocommit=False,
    ) as db:
        with db.cursor() as cur:
            cur.execute("SELECT @@port, DATABASE(), GET_LOCK('lumen_atlas_catalog_load', 10)")
            if cur.fetchone() != (3317, "lumen_atlas", 1):
                raise RuntimeError("Target identity or import lock check failed")
            # MySQL DDL commits implicitly. The two idempotent DDL statements precede all data writes.
            for statement in (ROOT / "schema.sql").read_text(encoding="utf-8").split(";"):
                if statement.strip():
                    cur.execute(statement)
            ensure_release_scoped_keys(cur)
            db.begin()
            cur.execute("SELECT snapshot_sha256 FROM catalog_release WHERE release_id = %s", (edition,))
            old = cur.fetchone()
            if old and old[0] != release["snapshot_sha256"]:
                raise ValueError("Existing edition has a different snapshot checksum")
            store_rows(cur, "catalog_release", RELEASE_FIELDS, [release])
            store_rows(cur, "catalog_study", STUDY_FIELDS, studies)
            cur.execute("SELECT " + ", ".join(STUDY_FIELDS) +
                        " FROM catalog_study WHERE release_id = %s ORDER BY paper_order", (edition,))
            expected = [tuple(s[f] for f in STUDY_FIELDS) for s in studies]
            if list(cur.fetchall()) != expected:
                raise RuntimeError("Full Table 1 readback failed")
            db.commit()
    print(f"Verified {edition} | {len(studies)} metadata records | local preview | {release['snapshot_sha256']}")


if __name__ == "__main__":
    main()

