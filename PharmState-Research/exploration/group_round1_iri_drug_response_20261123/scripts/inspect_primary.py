"""Read original author measurements, keys and gene coverage. Never fit or score."""

from common import *
from collections import Counter, defaultdict
from itertools import islice
import math, sqlite3, subprocess
import openpyxl as xl


def workbook(pmc, pattern):
    (path,) = list((SRC / pmc).glob(pattern))
    return xl.load_workbook(path, read_only=True, data_only=True)


def num(v):
    try:
        return math.isfinite(float(v))
    except (TypeError, ValueError):
        return False


def distinct(values, label):
    vals = list(values)
    assert len(vals) == len(set(vals)), label


def gene_sets():
    base = REPAIR / "exploration"
    cycle = (
        base
        / "cross_cancer_state_refinement_20261110/metadata/fixed_program_gene_sets.json"
    )
    drugs = (
        base
        / "cross_cancer_independent_validation_20261110/assets/drug_signatures.json"
    )
    (sig,) = [v for v in readj(drugs) if v["signature_id"] == "sig-20898"]
    groups = {
        "cycle164": set(readj(cycle)["cycle_program"]["common_raw4_remove_all11"]),
        "sig20898_up": set(sig["up"]),
        "sig20898_down": set(sig["down"]),
    }
    assert [len(g) for g in groups.values()] == [164, 250, 250]
    assert not groups["cycle164"] & (groups["sig20898_up"] | groups["sig20898_down"])
    return groups


def target_rows(cohort, sets, support):
    return [
        dict(
            cohort=cohort,
            panel=key,
            gene=g,
            n_usable_features=len(support.get(g, [])),
            source_features="|".join(sorted(str(v) for v in support.get(g, []))),
        )
        for key, genes in sets.items()
        for g in sorted(genes)
    ]


def uri(p):
    return Path(p).resolve().as_uri() + "?mode=ro"


def probe_support(features):
    chip = SRC / "annotation/hugene20sttranscriptcluster.sqlite"
    org = Path(
        os.environ.get(
            "PDO_ORGDB", "D:/Env/R-4.4.0/library/org.Hs.eg.db/extdata/org.Hs.eg.sqlite"
        )
    )
    assert org.exists(), "Set PDO_ORGDB to versioned org.Hs.eg.sqlite"
    with sqlite3.connect(uri(org), uri=True) as db:
        gene_to_symbol = dict(
            db.execute(
                "select genes.gene_id,gene_info.symbol from genes join gene_info using(_id)"
            )
        )
        org_version = dict(db.execute("select name,value from metadata"))
    probes = defaultdict(set)
    with sqlite3.connect(uri(chip), uri=True) as db:
        for probe, entrez in db.execute(
            "select probe_id,gene_id from probes where gene_id is not null"
        ):
            if probe in features:
                probes[probe].add(entrez)
        chip_version = dict(db.execute("select name,value from metadata"))
    by_gene = defaultdict(list)
    for probe, ids in probes.items():
        if len(ids) == 1:
            symbol = gene_to_symbol.get(next(iter(ids)))
            if symbol:
                by_gene[symbol].append(probe)
    savej(
        AUD / "annotation_versions.json",
        dict(
            chip=artifact(chip),
            chip_metadata=chip_version,
            organism_database=str(org),
            organism_database_sha256=hash_file(org),
            organism_metadata=org_version,
            policy="Only sample-matrix features with finite values in all arrays and exactly one Entrez ID, mapped to current official symbol. Multiple qualifying clusters per symbol reported, not collapsed or scored.",
        ),
    )
    return by_gene


def wetering(sets, coverage):
    pm = "PMC6428276"
    meta = {}
    probe_ids = set()
    finite_ids = set()
    with gzip.open(
        SRC / "geo/GSE64392_series_matrix.txt.gz", "rt", encoding="utf-8"
    ) as h:
        for row in csv.reader(h, delimiter="\t"):
            if not row:
                continue
            name = row[0]
            vals = row[1:]
            if name.startswith("!Sample_"):
                meta.setdefault(name, []).append(vals)
            if name == "ID_REF":
                sample_axis = vals
                assert sample_axis == meta["!Sample_geo_accession"][0]
            if name.isdigit():
                assert name not in probe_ids and len(vals) == len(sample_axis)
                probe_ids.add(name)
                if all(num(v) for v in vals):
                    finite_ids.add(name)
    titles = meta["!Sample_title"][0]
    source = meta["!Sample_source_name_ch1"][0]
    chars = meta["!Sample_characteristics_ch1"]
    donor = next(
        r for r in chars if all(v.startswith("individual: patient ") for v in r)
    )
    tissue = next(r for r in chars if all(v.startswith("tissue: ") for v in r))
    dicts = []
    by_line = {}
    for gsm, title, src, ind, tis in zip(
        sample_axis, titles, source, donor, tissue, strict=True
    ):
        m = re.fullmatch(r"p(\d+)([nt])([ab]?)", title)
        assert m
        n, kind, suffix = m.groups()
        assert ind == f"individual: patient {n}"
        malignant = kind == "t"
        assert (
            malignant
            == (src == "colon carcinoma organoids")
            == (tis == "tissue: colon tumor")
        )
        key = "P" + n + suffix if malignant else ""
        rec = dict(
            gsm=gsm,
            geo_title=title,
            geo_source=src,
            geo_individual=ind,
            geo_tissue=tis,
            donor="P" + n,
            tumor_line_key=key,
        )
        if malignant:
            assert key not in by_line
            by_line[key] = rec
        dicts.append(rec)
    q = workbook(pm, "*.xlsx")
    man, qry = q.worksheets
    drugs = [(i, r) for i, r in enumerate(man.values, 1) if r[0] == 1088]
    assert len(drugs) == 1 and drugs[0][1][1] == "Irinotecan trihydrochloride"
    rows = []
    counts = Counter()
    for i, r in enumerate(qry.values, 1):
        if r[1] != 1088:
            continue
        key, ident, drug, maxdose, ln_ic50, beta, auc = r[:7]
        assert drug == "Irinotecan" and maxdose == 5 and key in by_line
        rec = by_line[key]
        counts[key] += 1
        assert num(ln_ic50) and num(auc)
        rows.append(
            dict(
                source_xlsx_row=i,
                source_sheet=qry.title,
                drug_id=ident,
                drug_label_screen=drug,
                drug_label_reagent=drugs[0][1][1],
                max_concentration_uM=maxdose,
                source_ln_IC50=ln_ic50,
                source_BETA=beta,
                source_AUC=auc,
                reported_IC50_above_max=int(float(ln_ic50) > math.log(maxdose)),
                screen_organoid=key,
                **rec,
            )
        )
    q.close()
    for rec in dicts:
        n = counts[rec["tumor_line_key"]]
        rec.update(
            n_parent_records=n,
            status="matched_tumor_PDO"
            if n
            else (
                "tumor_RNA_without_parent_assay"
                if rec["tumor_line_key"]
                else "normal_organoid_excluded"
            ),
        )
    write(TAB / "utrecht_all_arrays.csv", dicts)
    write(TAB / "utrecht_parent_records.csv", rows)
    cov = target_rows("Utrecht_CRC_GSE64392", sets, probe_support(finite_ids))
    coverage.extend(cov)
    return dict(
        array_columns=len(titles),
        features=len(probe_ids),
        features_finite_all=len(finite_ids),
        tumor_arrays=len(by_line),
        healthy_arrays=len(titles) - len(by_line),
        tumor_donors=len({v["donor"] for v in by_line.values()}),
        parent_rows=len(rows),
        matched_PDO=len(counts),
        matched_donors=len({r["donor"] for r in rows}),
        repeats_range=[min(counts.values()), max(counts.values())],
        tumor_only_expr=sorted(by_line.keys() - counts.keys()),
        ln_ic50_above_max=sum(r["reported_IC50_above_max"] for r in rows),
        n_auc_finite=sum(num(r["source_AUC"]) for r in rows),
        panels={
            k: sum(v["n_usable_features"] > 0 for v in cov if v["panel"] == k)
            for k in sets
        },
    )


def heidelberg(sets, coverage):
    pm = "PMC10518256"
    w = workbook(pm, "*MOESM2_ESM.xlsx")
    r = list(w["Table S10"].values)
    assert r[0][:2] == ("Sample_id", "Sample name")
    manifest = {row[1]: (i, row[0], row[4]) for i, row in enumerate(r[1:], 2)}
    distinct((v[1] for v in manifest.values()), "ESPAC key")
    expr = w["Table S11"].values
    head = next(expr)
    assert set(head[1:]) == {v[1] for v in manifest.values()}
    distinct(head[1:], "expression axis")
    n = 0
    numrows = 0
    support = defaultdict(list)
    for i, row in enumerate(expr, 2):
        n += 1
        if all(num(v) for v in row[1:]):
            numrows += 1
            if row[0]:
                support[row[0]].append(i)
    w.close()
    f = workbook(pm, "*MOESM17_ESM.xlsx")
    a = list(f["EDF7efg"].values)
    assert "irinotecan" in a[2][2] and "SN-38" in a[2][6]
    out = []
    for i, row in enumerate(a[3:], 4):
        if row[0] is None:
            continue
        key = row[0]
        j, col, clinical = manifest[key]
        assert num(row[2])
        out.append(
            dict(
                sample_name=key,
                expr_id=col,
                clinical_type_author=clinical,
                S10_row=j,
                S11_column=head.index(col) + 1,
                EDF7efg_row=i,
                parent_IC50_uM=row[2],
                SN38_IC50_nM=row[6] if num(row[6]) else "",
                source_SN38_entry=row[6],
                prior_Krieger_person_link="unresolved",
                same_passage="unreported",
                same_aliquot="unreported",
            )
        )
    f.close()
    distinct((v["sample_name"] for v in out), "Heidelberg drug key")
    cov = target_rows("Heidelberg_PDAC_HD", sets, support)
    coverage.extend(cov)
    write(TAB / "heidelberg_parent_and_SN38.csv", out)
    return dict(
        manifest=len(manifest),
        expression_lines=len(head) - 1,
        expression_features=n,
        finite_features_all=numrows,
        parent_numeric_lines=len(out),
        SN38_numeric_lines=sum(num(r["SN38_IC50_nM"]) for r in out),
        demonstrably_independent_from_Krieger=0,
        panels={
            k: sum(v["n_usable_features"] > 0 for v in cov if v["panel"] == k)
            for k in sets
        },
    )


if __name__ == "__main__":
    main_gate()
    s = gene_sets()
    coverage = []
    result = {"Utrecht": wetering(s, coverage), "Heidelberg": heidelberg(s, coverage)}
    write(TAB / "primary_gene_coverage.csv", coverage)
    savej(AUD / "primary_counts.json", result)
    print(json.dumps(result, ensure_ascii=False))
