"""Read GEO expression and S2a/S2b identity columns only. No outcome enters this program."""

import csv
import gzip
import re
import sqlite3
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from common import (
    AUD,
    CHIP,
    EXPECTED,
    FROZEN_MAP,
    MATRIX,
    ORG,
    PANEL,
    PROJECT,
    R1,
    R3,
    S2,
    TAB,
    VERSION,
    check_inputs,
    current_source_path,
    donor_order,
    getj,
    putcsv,
    putj,
    readcsv,
    stamp,
)
from openpyxl import load_workbook
from scipy.stats import rankdata


def geo_matrix():
    meta = defaultdict(list)
    ids = []
    values = []
    with gzip.open(MATRIX, "rt", encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            if row[0].startswith("!Sample_"):
                meta[row[0]].append(row[1:])
            elif row[0] == "ID_REF":
                assert row[1:] == meta["!Sample_geo_accession"][0]
            elif row[0].isdigit():
                ids.append(row[0])
                values.append(row[1:])
    arrays = meta["!Sample_geo_accession"][0]
    assert len(set(ids)) == len(ids) == 53617 and len(set(arrays)) == len(arrays) == 37
    assert set(meta["!Sample_platform_id"][0]) == {"GPL16686"}
    assert (
        len(set(meta["!Sample_data_processing"][0])) == 1
        and "rma_sketch" in meta["!Sample_data_processing"][0][0]
    )
    df = pd.DataFrame(values, index=ids, columns=arrays, dtype=float)
    return meta, df


def sample_identity(meta):
    gsms = meta["!Sample_geo_accession"][0]
    traits = meta["!Sample_characteristics_ch1"]
    people = next(
        row for row in traits if all(x.startswith("individual: patient ") for x in row)
    )
    tissues = next(row for row in traits if all(x.startswith("tissue: ") for x in row))
    sources = meta["!Sample_source_name_ch1"][0]
    by_line = {}
    arrays = []
    for gsm, title, person, tissue, source in zip(
        gsms, meta["!Sample_title"][0], people, tissues, sources, strict=True
    ):
        m = re.fullmatch(r"p(\d+)([nt])([ab]?)", title)
        assert m and person == "individual: patient " + m[1]
        tumor = m[2] == "t"
        assert (
            tumor
            == (tissue == "tissue: colon tumor")
            == (source == "colon carcinoma organoids")
        )
        donor = "P" + m[1]
        pdo = donor + m[3] if tumor else ""
        rec = {
            "gsm": gsm,
            "native_title": title,
            "geo_source": source,
            "geo_tissue": tissue,
            "geo_individual": person,
            "donor": donor,
            "pdo": pdo,
        }
        if tumor:
            assert pdo not in by_line
            by_line[pdo] = rec
        arrays.append(rec)
    return arrays, by_line


def drug_keys(by_line):
    wb = load_workbook(S2, read_only=True, data_only=True)
    a, b = wb.worksheets
    assert (a.title, b.title) == ("Supplemental Table S2a", "Supplemental Table S2b")
    reagent = [
        (i, row)
        for i, row in enumerate(a.iter_rows(values_only=True, max_col=5), 1)
        if row[0] == 1088
    ]
    assert (
        len(reagent) == 1
        and reagent[0][0] == 46
        and reagent[0][1][1:4] == ("Irinotecan trihydrochloride", "TOP1", 5)
    )
    records = []
    # Select S2b columns A:D. Columns E:G with fitted endpoints are excluded here.
    for i, (pdo, drug_id, label, max_um) in enumerate(
        b.iter_rows(values_only=True, max_col=4), 1
    ):
        if drug_id != 1088:
            continue
        assert pdo in by_line and label == "Irinotecan" and max_um == 5
        rec = by_line[pdo]
        records.append(
            {
                "source_sheet": b.title,
                "source_row": i,
                "pdo": pdo,
                "donor": rec["donor"],
                "gsm": rec["gsm"],
                "drug_id": drug_id,
                "screen_label": label,
                "reagent_label": reagent[0][1][1],
                "s2a_row": 46,
                "max_uM": max_um,
                "lower_nominal_uM": 5 / 256,
                "days": 6,
                "readout": "CellTiter-Glo",
                "drug_entity": "parent irinotecan, assay salt as printed",
            }
        )
    wb.close()
    return records


def read_mapping(probes):
    probes = set(probes)
    cluster_ids = defaultdict(set)
    with sqlite3.connect(CHIP.as_uri() + "?mode=ro", uri=True) as db:
        for probe, eg in db.execute(
            "SELECT probe_id,gene_id FROM probes WHERE gene_id IS NOT NULL"
        ):
            if probe in probes:
                cluster_ids[probe].add(eg)
    with sqlite3.connect(ORG.resolve().as_uri() + "?mode=ro", uri=True) as db:
        symbols = dict(
            db.execute(
                "SELECT genes.gene_id,gene_info.symbol FROM genes JOIN gene_info USING(_id)"
            )
        )
    rows = []
    for probe, egs in sorted(cluster_ids.items()):
        if len(egs) == 1:
            eg = next(iter(egs))
            if symbols.get(eg):
                rows.append({"probe": probe, "entrez": eg, "symbol": symbols[eg]})
    return pd.DataFrame(rows), {
        "n_no_annotated_entrez": len(probes - cluster_ids.keys()),
        "n_multi_entrez": sum(len(v) > 1 for v in cluster_ids.values()),
        "n_single_entrez_without_symbol": sum(
            len(v) == 1 and not symbols.get(next(iter(v))) for v in cluster_ids.values()
        ),
    }


def panel_check(mapped, cfg):
    previous = [x for x in readcsv(FROZEN_MAP) if x["cohort"] == "Utrecht_CRC_GSE64392"]
    by_symbol = mapped.groupby("symbol")["probe"].agg(lambda x: sorted(x)).to_dict()
    cycle = getj(PROJECT / current_source_path(cfg["inputs"]["cycle_gene_set"]["path"]))["cycle_program"][
        "common_raw4_remove_all11"
    ]
    sig = next(
        x
        for x in getj(PROJECT / current_source_path(cfg["inputs"]["drug_signature_set"]["path"]))
        if x["signature_id"] == "sig-20898"
    )
    source_lists = dict(zip(PANEL, map(set, (cycle, sig["up"], sig["down"]))))
    selected = defaultdict(list)
    checked = []
    for x in previous:
        group, g = x["panel"], x["gene"]
        hits = by_symbol.get(g, [])
        assert hits == sorted(filter(None, x["source_features"].split("|"))) and len(
            hits
        ) == int(x["n_usable_features"])
        if hits:
            selected[group].append(g)
        checked.append(
            {
                "panel": group,
                "gene": g,
                "n_unique_clusters": len(hits),
                "cluster_ids": "|".join(hits),
                "in_indicator": bool(hits),
                "mapping_version": VERSION,
            }
        )
    for group in PANEL:
        assert {x["gene"] for x in checked if x["panel"] == group} == source_lists[
            group
        ] and len(selected[group]) == EXPECTED[group]
    assert len(checked) == 664 and not set(selected[PANEL[0]]) & (
        set(selected[PANEL[1]]) | set(selected[PANEL[2]])
    )
    assert not set(selected[PANEL[1]]) & set(selected[PANEL[2]])
    return selected, checked


def main():
    cfg = check_inputs(
        "matrix",
        "chip_db",
        "org_db",
        "frozen_gene_map",
        "cycle_gene_set",
        "drug_signature_set",
        "line_manifest",
        "array_manifest",
        "drug_book",
        "publisher_book",
        "r3_counts",
    )
    meta, expression = geo_matrix()
    arrays, by_line = sample_identity(meta)
    records = drug_keys(by_line)
    by_pdo = defaultdict(list)
    for row in records:
        by_pdo[row["pdo"]].append(row)
    assert len(records) == 60 and len(by_pdo) == 19
    old = {x["pdo"]: x for x in readcsv(R1 / "tables/utrecht_line_denominators.csv")}
    old3 = {x["PDO"]: x for x in readcsv(R3 / "tables/line_denominators.csv")}
    assert set(by_pdo) == set(old) == set(old3)
    for pdo, rs in by_pdo.items():
        ids = "|".join(str(row["source_row"]) for row in rs)
        assert (rs[0]["donor"], rs[0]["gsm"], ids) == (
            old[pdo]["donor"],
            old[pdo]["gsm"],
            old[pdo]["S2b_source_rows"],
        )
        assert (ids, int(old3[pdo]["n_AUC"]), old3[pdo]["donor"]) == (
            old3[pdo]["S2b_rows"],
            len(rs),
            rs[0]["donor"],
        )
    old_arrays = {x["gsm"]: x for x in readcsv(R1 / "tables/utrecht_all_arrays.csv")}
    assert set(old_arrays) == set(expression.columns)
    for rec in arrays:
        rec["n_parent_records"] = len(by_pdo.get(rec["pdo"], []))
        rec["status"] = (
            "matched_tumor_PDO"
            if rec["n_parent_records"]
            else (
                "tumor_RNA_without_parent_assay"
                if rec["pdo"]
                else "normal_organoid_excluded"
            )
        )
        prev = old_arrays[rec["gsm"]]
        assert (rec["native_title"], rec["donor"], rec["pdo"], rec["status"]) == (
            prev["geo_title"],
            prev["donor"],
            prev["tumor_line_key"],
            prev["status"],
        )
    putcsv(TAB / "array_disposition_37.csv", arrays)
    putcsv(TAB / "s2b_keys_60.csv", records)
    finite = np.isfinite(expression).all(axis=1)
    mapped, excluded = read_mapping(expression.index[finite])
    selected, coverage = panel_check(mapped, cfg)
    putcsv(TAB / "panel_coverage_664.csv", coverage)
    # This frozen annotation is reusable as the explicit rank background and as input to an independent scorer.
    mapped.to_csv(
        TAB / "rank_background_map.csv.gz",
        index=False,
        encoding="utf-8",
        lineterminator="\n",
        compression={"method": "gzip", "mtime": 0},
    )
    eligible = sorted(
        (r for r in arrays if r["n_parent_records"]),
        key=lambda r: (donor_order(r["donor"]), r["pdo"]),
    )
    gsms = [r["gsm"] for r in eligible]
    tmp = expression.loc[mapped["probe"], gsms].copy()
    tmp.index = mapped["symbol"]
    genes = tmp.groupby(level=0, sort=True).median()
    B = len(genes)
    ranks = pd.DataFrame(
        rankdata(genes.values, axis=0, method="average") / B,
        index=genes.index,
        columns=gsms,
    )
    assert np.isfinite(ranks.values).all() and np.allclose(
        ranks.mean(axis=0), (B + 1) / (2 * B)
    )
    values = {key: ranks.loc[members].mean(axis=0) for key, members in selected.items()}
    lines = []
    for rec in eligible:
        g = rec["gsm"]
        p = rec["pdo"]
        lines.append(
            {
                "pdo": p,
                "donor": rec["donor"],
                "gsm": g,
                "geo_title": rec["native_title"],
                "n_s2b": len(by_pdo[p]),
                "s2b_rows": old[p]["S2b_source_rows"],
                "n_background": B,
                "n_cycle": 158,
                "n_sig_up": 238,
                "n_sig_down": 228,
                "cycle_rank": values[PANEL[0]][g],
                "up_rank": values[PANEL[1]][g],
                "down_rank": values[PANEL[2]][g],
                "signature_rank": values[PANEL[1]][g] - values[PANEL[2]][g],
                "genes_with_tied_intensity": int(genes[g].duplicated(keep=False).sum()),
                "tie_excess_count": B - genes[g].nunique(),
                "score_version": VERSION,
                "tissue": "colorectal carcinoma PDO",
                "baseline_rna": "standard 2-day HISC culture, no drug exposure described",
                "same_line": "verified",
                "same_passage": "unknown",
                "same_aliquot": "unknown",
                "rna_assay_order": "exact chronology unreported",
            }
        )
    putcsv(TAB / "blind_line_scores_19.csv", lines)
    donor_rows = []
    for donor in sorted({r["donor"] for r in lines}, key=donor_order):
        line = [r for r in lines if r["donor"] == donor]
        donor_rows.append(
            {
                "donor": donor,
                "n_lines": len(line),
                "pdos": "|".join(r["pdo"] for r in line),
                "gsms": "|".join(r["gsm"] for r in line),
                "n_s2b": sum(r["n_s2b"] for r in line),
                "line_weights": "|".join(str(1 / len(line)) for r in line),
                "held_out_as_one_donor": True,
            }
        )
    assert len(donor_rows) == 18 and [
        r["pdos"] for r in donor_rows if r["n_lines"] == 2
    ] == ["P19a|P19b"]
    putcsv(TAB / "blind_donor_design_18.csv", donor_rows)
    X = np.array([[r["cycle_rank"], r["signature_rank"]] for r in lines])
    who = np.array([r["donor"] for r in lines])
    diagnostics = []
    for omitted in [""] + [r["donor"] for r in donor_rows]:
        for held in sorted(set(who) - {omitted}, key=donor_order):
            mask = (who != held) & (who != omitted)
            counts = Counter(who[mask])
            w = np.array([1 / counts[d] for d in who[mask]])
            xx = X[mask]
            center = np.average(xx, axis=0, weights=w)
            scale = np.sqrt(np.average((xx - center) ** 2, axis=0, weights=w))
            Z = np.column_stack((np.ones(len(xx)), (xx - center) / scale))
            A = Z * np.sqrt(w[:, None])
            diagnostics.append(
                {
                    "deleted": omitted,
                    "held_out": held,
                    "n_train_donors": len(counts),
                    "n_train_lines": len(xx),
                    "training_rank": int(np.linalg.matrix_rank(A)),
                    "training_columns": 3,
                    "weighted_scaled_condition": float(np.linalg.cond(A)),
                    "train_C_mean": center[0],
                    "train_S_mean": center[1],
                    "train_C_sd": scale[0],
                    "train_S_sd": scale[1],
                }
            )
    assert all(v["training_rank"] == 3 for v in diagnostics)
    putcsv(TAB / "blind_training_support.csv", diagnostics)
    summary = dict(
        checked_at=stamp(),
        inputs="GEO matrix, two SQLite annotations, masks and raw S2a/A:D S2b identity; no S2b numerical outcomes in scoring",
        matrix_probes=len(expression),
        probes_finite_on_all=int(finite.sum()),
        arrays=len(arrays),
        tumor_arrays=len(by_line),
        normal_arrays=sum(not a["pdo"] for a in arrays),
        tumor_without_assay=sorted(k for k in by_line if k not in by_pdo),
        lines=len(lines),
        donors=len(donor_rows),
        drug_records=len(records),
        usable_clusters=len(mapped),
        background_symbols=B,
        panel_supported=EXPECTED,
        n_missing_line_scores=int(np.isnan(X).sum()),
        max_train_condition=max(x["weighted_scaled_condition"] for x in diagnostics),
        full_rank_training_sets=len(diagnostics),
        cycle_range=[float(X[:, 0].min()), float(X[:, 0].max())],
        signature_range=[float(X[:, 1].min()), float(X[:, 1].max())],
        array_protocol={
            k: meta[k][0][0]
            for k in [
                "!Sample_treatment_protocol_ch1",
                "!Sample_data_processing",
                "!Sample_extract_protocol_ch1",
                "!Sample_platform_id",
            ]
        },
        **excluded,
    )
    w_all = np.array([1 / Counter(who)[d] for d in who])
    centered = X - np.average(X, axis=0, weights=w_all)
    cov = (centered * w_all[:, None]).T @ centered / w_all.sum()
    summary["donor_weighted_predictor_correlation"] = float(
        cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1])
    )
    putj(AUD / "blind_scoring.json", summary)
    print(
        len(donor_rows),
        len(lines),
        B,
        EXPECTED,
        summary["cycle_range"],
        summary["signature_range"],
    )


if __name__ == "__main__":
    main()
