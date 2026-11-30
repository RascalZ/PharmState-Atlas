"""Import or check immutable manuscript figure sources in the local Lumen Atlas database."""
import argparse
import csv
import hashlib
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


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(text):
    if text == "":
        return None
    result = float(text)
    require(math.isfinite(result), f"Non-finite source value: {text}")
    return result


def count(text):
    if text == "":
        return None
    value = Decimal(text)
    require(value.is_finite() and value == value.to_integral_value() and value >= 0,
            f"Invalid count: {text}")
    return int(value)


def ids(text):
    return text.split("|") if text else []


def donor_label(qualified, dataset):
    prefix = dataset + "::"
    require(qualified.startswith(prefix), "Donor does not belong to source study")
    return qualified[len(prefix):]


def prepare(panel, row):
    dataset = row.get("dataset_id", "GSE294559")
    slug = "krieger" if dataset == "Krieger2021_PDAC" else dataset.lower()
    payload = dict(donor=None, plotted=True, reason=None, highN=None, lowN=None,
                   unitIds=[], upstreamFile=row.get("source_file"),
                   upstreamLine=count(row.get("source_line", "")))
    if panel == "1A":
        require(row["comparison"] == "both", "Unexpected grouping for Figure 1A")
        payload.update(
            donor=donor_label(row["donor_id"], dataset), plotted=row["plotted"] == "yes",
            reason=row["hold_reasons"] or None, highN=count(row["S"]), lowN=count(row["R"]),
            unitIds=ids(row["fit_units"]), value=number(row["effect164"]),
            nearZero=row["near_zero"] == "True", fitUnits=count(row["n_fit_units"]),
            registeredUnits=count(row["n_registered_units"]), measurement=row["measurement"],
        )
        require(payload["plotted"] == (payload["value"] is not None), "Figure 1A availability")
    elif panel == "1B":
        real = row["kind"] == "real"
        payload.update(
            plotted=row["plotted"] == "yes", reason=row["reason"] or None,
            highN=count(row["real_S"] if real else row["control_S"]),
            lowN=count(row["real_R"] if real else row["control_R"]),
            unitIds=ids(row["units"]), value=number(row["plotted_value"]),
            kind=row["kind"], setId=row["set_id"], bank=row["bank"],
            donors=[donor_label(name, dataset) for name in ids(row["donors"])],
            donorN=count(row["n_paired_donors"]), unitN=count(row["n_paired_units"]),
            realHighN=count(row["real_S"]), realLowN=count(row["real_R"]),
            matchPass=row["match_pass"] == "True",
            measurement="cell" if slug == "krieger" else "nucleus",
        )
        require(payload["plotted"] == (payload["matchPass"] and payload["value"] is not None),
                "Figure 1B match and plot flags")
        require(payload["donorN"] == len(set(payload["donors"])) and
                payload["unitN"] == len(set(payload["unitIds"])), "Figure 1B population mismatch")
    elif panel == "1C":
        require(row["comparison"] == "both", "Unexpected grouping for Figure 1C")
        payload.update(donor=row["donor"], highN=count(row["S"]), lowN=count(row["R"]),
                       unitIds=[row["unit_id"]], rna=number(row["same_RNA_M2"]),
                       atac=number(row["same_ATAC_Z_M2"]), measurement="nucleus")
    elif panel == "2":
        require((row["version"], row["apoptosis_genes"], row["EMT_genes"], row["hypoxia_genes"],
                 row["signature_id"], row["signature_source"]) ==
                ("fixed_full", "159", "194", "190", "sig-21426", "CTRP"), "Figure 2 signature/program version")
        high, low = number(row["S_fraction"]), number(row["R_fraction"])
        payload.update(
            donor=donor_label(row["donor_id"], dataset), plotted=row["status"] == "ESTIMABLE_ACTUAL",
            reason=row["reason"] or None, highN=count(row["n_S"]), lowN=count(row["n_R"]),
            unitIds=[row["unit_id"]], measurement={"single_cell": "cell", "single_nucleus": "nucleus"}[row["data_type"]],
            method={"ucell_signed": "UCell", "bcs": "Beyondcell"}[row["method"]],
            highEvents=count(row["events_S"]), lowEvents=count(row["events_R"]),
            highPct=high * 100 if high is not None else None, lowPct=low * 100 if low is not None else None,
            differencePP=number(row["difference_pp"]), modelStatus=row["model_status"],
            modelReason=row["model_reason"] or None,
            candidateHighN=count(row["candidate_n_S"]), candidateLowN=count(row["candidate_n_R"]),
        )
        if payload["plotted"]:
            for group, fraction in [("high", high), ("low", low)]:
                n, events = payload[group + "N"], payload[group + "Events"]
                require(n > 0 and events <= n and math.isclose(fraction, events/n, abs_tol=1e-12),
                        "Figure 2 event count and fraction mismatch")
            require(math.isclose(payload["differencePP"], (high-low)*100, abs_tol=1e-9), "Figure 2 difference")
        else:
            require(all(payload[k] is None for k in (
                "highN", "lowN", "highPct", "lowPct", "highEvents", "lowEvents", "differencePP"
            )), "Figure 2 unresolved observation has unexpected measurements")
    return slug, payload


def check_figure_totals(records):
    def subset(panel):
        return [(slug, data) for p, slug, _, data in records if p == panel and data["plotted"]]

    a, b, c, ox = [subset(p) for p in ("1A", "1B", "1C", "2")]
    require(len(records) == 483 and [len(s) for s in (a,b,c,ox)] == [35,363,9,31], "Unexpected panel counts")
    require(sum(x["value"] > 0 for _, x in a) == 34 and sum(x["fitUnits"] for _, x in a) == 47,
            "Figure 1A donor or culture totals")
    for selected, high, low in [(a, 21912, 21940), (c, 5446, 5470)]:
        require(sum(x["highN"] for _,x in selected) == high and sum(x["lowN"] for _,x in selected) == low,
                "Figure 1 cell/nucleus denominator")
    for slug, donors, lists, ref in [("gse294559",9,170,0.0878259553046424),
                                     ("krieger",12,191,0.17705982872391024)]:
        group = [x for study, x in b if study == slug]
        signature, = [x for x in group if x["kind"] == "real"]
        control = [x for x in group if x["kind"] == "control"]
        observed = {x["donor"] for study, x in a if study == slug}
        require(len(group) == lists + 1 and len(control) == lists and signature["value"] == ref,
                "Figure 1B real signature or number of controls")
        require(len(observed) == donors and all(set(x["donors"]) == observed for x in group),
                "Figure 1B matched donor set")
        require(max(x["value"] for x in control) < ref, "Figure 1B exceedance count")
    require(sum(x["rna"] > 0 and x["atac"] > 0 for _, x in c) == 7, "Figure 1C paired positive donors")
    require(Counter(x["modelStatus"] for _,x in ox) == {"eligible":27, "HOLD_conditional":4},
            "Figure 2 model status")
    p100 = {x["method"]: (x["highEvents"],x["highN"],x["lowEvents"],x["lowN"])
            for _,x in ox if x["donor"] == "p100"}
    require(p100 == {"UCell":(39,850,15,285), "Beyondcell":(55,952,11,429)}, "Figure 2 p100 source values")


def load_snapshot():
    manifest = json.loads((HERE / "manifest.json").read_text(encoding="utf-8"))
    require((manifest["release_id"],manifest["publication_status"]) == (RELEASE,"local_preview"),
            "Unexpected manifest or release status")
    records = []
    sources = []
    for panel in ("1A", "1B", "1C", "2"):
        source = manifest["sources"][panel]
        filename = HERE / "sources" / Path(source["source_path"]).name
        require(hashlib.sha256(filename.read_bytes()).hexdigest() == source["sha256"], "Changed source " + filename.name)
        sources.append((panel, source["source_path"], source["sha256"], source["row_count"]))
        with filename.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream)
            for row in reader:
                slug, data = prepare(panel, row)
                records.append((panel, slug, reader.line_num, data))
            require(reader.line_num == source["row_count"] + 1, "Unexpected physical row count")
    check_figure_totals(records)
    return sources, records


def check_database(cur, sources, records):
    cur.execute("SELECT panel,source_path,sha256,row_count FROM figure_source WHERE release_id=%s ORDER BY panel",
                (RELEASE,))
    require(list(cur.fetchall()) == sources, "Stored figure source provenance differs from manifest")
    cur.execute("SELECT panel,study_slug,source_row,payload FROM figure_record "
                "WHERE release_id=%s ORDER BY panel,source_row", (RELEASE,))
    rows = [(panel, slug, line, json.loads(payload)) for panel, slug, line, payload in cur.fetchall()]
    require(rows == records, "Stored figure records differ from frozen sources")


def run(check_only):
    sources, records = load_snapshot()
    with open_connection("reader" if check_only else "writer") as db, db.cursor() as cur:
        cur.execute("SELECT DATABASE(),@@port,@@datadir")
        name, port, datadir = cur.fetchone()
        require((name, port, Path(datadir).resolve()) == ("lumen_atlas", 3317, DATA.resolve()), "Unexpected MySQL instance")
        if not check_only:
            cur.execute("SELECT GET_LOCK('lumen_atlas_figure_import',10)")
            require(cur.fetchone()[0] == 1, "Could not lock figure import")
            for statement in (HERE / "schema.sql").read_text(encoding="utf-8").split(";"):
                if statement.strip():
                    cur.execute(statement)
        db.begin()
        try:
            cur.execute("SELECT publication_status FROM catalog_release WHERE release_id=%s", (RELEASE,))
            require(cur.fetchone() == ("local_preview",), "Catalog release status does not allow local preview import")
            cur.execute("SELECT COUNT(*) FROM figure_source WHERE release_id=%s", (RELEASE,))
            source_count = cur.fetchone()[0]
            if not check_only and source_count == 0:
                cur.executemany("INSERT INTO figure_source (release_id,panel,source_path,sha256,row_count) "
                                "VALUES (%s,%s,%s,%s,%s)", [(RELEASE,*src) for src in sources])
                cur.executemany("INSERT INTO figure_record (release_id,panel,study_slug,source_row,payload) "
                                "VALUES (%s,%s,%s,%s,%s)",
                                [(RELEASE,panel,slug,line,json.dumps(data,allow_nan=False,ensure_ascii=False))
                                 for panel,slug,line,data in records])
            check_database(cur, sources, records)
            db.commit()
        except Exception:
            db.rollback()
            raise
    print(f"Verified {len(sources)} frozen sources and {len(records)} rows for {RELEASE} (local preview).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true", help="Compare the stored release using only the reader account")
    run(parser.parse_args().check_only)

