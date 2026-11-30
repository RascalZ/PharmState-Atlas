"""Endpoint-only measurement audit. The score matrix and predictor outputs are never read here."""

from collections import Counter, defaultdict
from math import isfinite
from statistics import median

from common import (
    AUD,
    R3,
    S2,
    TAB,
    check_inputs,
    donor_order,
    putcsv,
    putj,
    readcsv,
    stamp,
)
from openpyxl import load_workbook


def main():
    check_inputs(
        "drug_book",
        "publisher_book",
        "endpoint_rows",
        "line_manifest",
        "endpoint_audit",
    )
    keys = {int(r["source_row"]): r for r in readcsv(TAB / "s2b_keys_60.csv")}
    prior = readcsv(R3 / "tables/utrecht_60_auc.csv")
    assert len(prior) == len(keys) == 60
    reference = {int(r["S2b_excel_row"]): r for r in prior}
    w = load_workbook(S2, read_only=True, data_only=True)
    sh = w["Supplemental Table S2b"]
    hits = []
    for i, row in enumerate(sh.iter_rows(values_only=True, max_col=7), 1):
        if row[1] != 1088:
            continue
        assert i in keys and i in reference
        k = keys[i]
        p = reference[i]
        assert (
            k["pdo"] == row[0] == p["PDO"]
            and k["donor"] == p["donor"]
            and row[2:4] == ("Irinotecan", 5)
        )
        a = float(row[6])
        assert isfinite(a) and a == float(p["author_AUC"])
        hits.append(
            {
                "pdo": k["pdo"],
                "donor": k["donor"],
                "gsm": k["gsm"],
                "s2b_row": i,
                "drug_id": 1088,
                "published_AUC": a,
                "days": 6,
                "max_uM": 5,
                "lower_nominal_uM": 5 / 256,
            }
        )
    w.close()
    assert set(keys) == {r["s2b_row"] for r in hits}
    putcsv(TAB / "published_auc_60.csv", hits)
    groups = defaultdict(list)
    for x in hits:
        groups[x["pdo"]].append(x)
    out = []
    for pdo, rs in sorted(
        groups.items(), key=lambda item: (donor_order(item[1][0]["donor"]), item[0])
    ):
        a = [v["published_AUC"] for v in rs]
        out.append(
            {
                "pdo": pdo,
                "donor": rs[0]["donor"],
                "gsm": rs[0]["gsm"],
                "s2b_rows": "|".join(str(v["s2b_row"]) for v in rs),
                "n_repeats": len(a),
                "auc_median": median(a),
                "auc_min": min(a),
                "auc_max": max(a),
                "assay_version": "van_de_Wetering_2015_S2b_1088_6d",
                "source_sheet": sh.title,
                "unit": "dimensionless normalized relative viability AUC",
                "direction": "higher = more remaining viability",
                "same_passage": "unknown",
                "same_aliquot": "unknown",
                "plate_or_run": "unreported",
            }
        )
    putcsv(TAB / "line_auc_medians_19.csv", out)
    putj(
        AUD / "endpoint_measurement.json",
        {
            "checked_at": stamp(),
            "source_sheet": sh.title,
            "rows": len(hits),
            "lines": len(out),
            "donors": len({x["donor"] for x in out}),
            "n_nonfinite_auc": 0,
            "original_and_prior_equal": 60,
            "aggregation": "median within the author line; even counts mean the two middle measurements",
            "technical_repeat_count_distribution": dict(
                Counter(r["n_repeats"] for r in out)
            ),
            "line_median_range": [
                min(r["auc_median"] for r in out),
                max(r["auc_median"] for r in out),
            ],
            "records_with_confirmed_plate_and_well": 0,
            "endpoint_fields_used": "original S2b published AUC only",
            "predictors_read": False,
            "article": "DOI 10.1016/j.cell.2015.03.053",
        },
    )
    print("Endpoint only:", len(hits), "published rows,", len(out), "line medians")


if __name__ == "__main__":
    main()
