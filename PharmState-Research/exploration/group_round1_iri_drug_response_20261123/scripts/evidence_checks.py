from inspect_primary import *
import tempfile, shutil, zipfile


def independent():
    args = [str(SRC / "geo/GSE64392_series_matrix.txt.gz")]
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "table.xlsx"
        shutil.copyfile(next((SRC / "PMC6428276").glob("*.xlsx")), src)
        dest = Path(td) / "readback.csv"
        proc = subprocess.run(
            [
                os.environ.get("PDO_RSCRIPT", "D:/Env/R-4.4.0/bin/Rscript.exe"),
                str(ROOT / "scripts/independent_check.R"),
                *args,
                str(src),
                str(dest),
            ],
            check=True,
            capture_output=True,
        )
        r = read(dest)
    p = read(TAB / "utrecht_parent_records.csv")
    assert len(r) == len(p) == 60
    for a, b in zip(r, p, strict=True):
        assert (a["source_row"], a["organoid"], a["donor"], a["gsm"]) == (
            b["source_xlsx_row"],
            b["screen_organoid"],
            b["donor"],
            b["gsm"],
        )
        assert (
            abs(float(a["IC50"]) - float(b["source_ln_IC50"])) < 1e-10
            and abs(float(a["AUC"]) - float(b["source_AUC"])) < 1e-10
        )
    write(AUD / "independent_utrecht_readback.csv", r)
    return len(r)


def unresolved_probes():
    org = Path(
        os.environ.get(
            "PDO_ORGDB", "D:/Env/R-4.4.0/library/org.Hs.eg.db/extdata/org.Hs.eg.sqlite"
        )
    )
    missing = {
        r["gene"]
        for r in read(TAB / "primary_gene_coverage.csv")
        if r["cohort"].startswith("Utrecht")
        and r["panel"] == "cycle164"
        and r["n_usable_features"] == "0"
    }
    rows = []
    with gzip.open(
        SRC / "geo/GSE64392_series_matrix.txt.gz", "rt", encoding="utf8"
    ) as f:
        measured = {s.split("\t")[0] for s in f if s[:1].isdigit()}
    with (
        sqlite3.connect(uri(org), uri=True) as g,
        sqlite3.connect(
            uri(SRC / "annotation/hugene20sttranscriptcluster.sqlite"), uri=True
        ) as c,
    ):
        for symbol in sorted(missing):
            ids = g.execute(
                "select gene_id from genes join gene_info using(_id) where symbol=?",
                (symbol,),
            ).fetchall()
            assert len(ids) == 1
            geneid = ids[0][0]
            probes = {
                r[0]
                for r in c.execute(
                    "select distinct probe_id from probes where gene_id=?", (geneid,)
                )
            } & measured
            assert probes
            for probe in sorted(probes):
                genes = {
                    r[0]
                    for r in c.execute(
                        "select gene_id from probes where probe_id=?", (probe,)
                    )
                }
                assert len(genes) > 1
                rows.append(
                    dict(
                        requested_gene=symbol,
                        entrez=geneid,
                        measured_cluster=probe,
                        all_annotated_Entrez="|".join(sorted(genes)),
                        n_distinct_genes=len(genes),
                    )
                )
    write(TAB / "utrecht_ambiguous_cycle_probes.csv", rows)
    return sorted(missing)


def extra():
    w = workbook("PMC6112415", "*.xlsx")
    cells = []
    for i, r in enumerate(w["Table S5"].values, 1):
        if r[0] not in list("BCDEFG"):
            continue
        for j, v in enumerate(r[2:12], 3):
            if v:
                cells.append(dict(plate_row=r[0], workbook_row=i, col_index=j, name=v))
    w.close()
    write(TAB / "icr_drug_plate.csv", cells)
    assert sum(r["name"] == "Irinotecan" for r in cells) == 1
    pdf = SRC / "PMC6112415/ICR_supplemental_methods.pdf"
    for page in [33, 34]:
        subprocess.run(
            [
                "pdftoppm",
                "-f",
                str(page),
                "-l",
                str(page),
                "-r",
                "115",
                "-png",
                "-singlefile",
                str(pdf),
                str(AUD / f"ICR_page_{page}"),
            ],
            check=True,
            capture_output=True,
        )
    # Read the passage/SN38 data and patient identity conflicts directly from local author records.
    soft = (
        PROJECT / "NEW/evidence/search/geo_sra/GSE312260_family.soft.txt"
    ).read_text(encoding="utf8")
    samples = []
    for s in soft.split("^SAMPLE = ")[1:]:

        def f(name):
            m = re.search("^!Sample_" + name + " = (.*)$", s, re.M)
            return m.group(1) if m else ""

        samples.append(
            dict(
                gsm=s.splitlines()[0],
                title=f("title"),
                GEO_source=f("source_name_ch1"),
                prep_mentions_PBMC=int("PBMC" in f("extract_protocol_ch1")),
                actual_assay="SN-38",
                duration_h=72,
                endpoint="CCK-8",
                predose_identity_accepted=0,
            )
        )
    write(TAB / "GSE312260_identity.csv", samples)
    return dict(
        S5_compounds=len([r for r in cells if r["name"] != "DMSO"]),
        GSE312260_conflicts=sum(r["prep_mentions_PBMC"] for r in samples),
    )


def main():
    gate = main_gate()
    before = readj(AUD / "contract.json")
    for v in before["inputs"] + before["skills"]:
        assert hash_file(PROJECT / v["path"]) == v["sha256"], v["path"]
    u = readj(AUD / "primary_counts.json")
    o = readj(AUD / "alternative_counts.json")
    checks = dict(
        utrecht_readxl_matches=independent(),
        excluded_cycle_genes=unresolved_probes(),
        **extra(),
    )
    assert (u["Utrecht"]["matched_PDO"], u["Utrecht"]["matched_donors"]) == (19, 18)
    assert u["Heidelberg"]["parent_numeric_lines"] == 31
    assert all(r["IC50_uM"] for r in read(TAB / "oncotrack_parent_keys.csv"))
    assert checks["S5_compounds"] == 55 and checks["GSE312260_conflicts"] == 2
    assert o["Mo"]["parent_PDO"] == 50 and o["Oslo"]["matched_SN38"] == 91
    result = dict(
        at=now(),
        status="PASS_read_only_source_linkage",
        **checks,
        release=gate["release"],
        scope=gate["allowed_use"],
        pharmacology_models_fitted=0,
        original_gate_inputs_unchanged=True,
    )
    savej(AUD / "verification.json", result)
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
