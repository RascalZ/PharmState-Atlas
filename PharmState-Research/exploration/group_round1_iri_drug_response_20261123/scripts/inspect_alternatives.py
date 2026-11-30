"""Audit cohorts with incomplete, mismatched, controlled or metabolite-only inputs."""

from inspect_primary import *
from collections import Counter
import io, zipfile, shutil, tempfile


def mo_fudan():
    (path,) = list((SRC / "PMC9631073").glob("*.xls"))
    rscript = os.environ.get("PDO_RSCRIPT", "D:/Env/R-4.4.0/bin/Rscript.exe")
    # Windows libxls requires a path representable in the current locale.
    with tempfile.TemporaryDirectory() as temp:
        safe = Path(temp) / "input.xls"
        js = Path(temp) / "sheets.json"
        shutil.copyfile(path, safe)
        subprocess.run(
            [rscript, str(ROOT / "scripts/legacy_excel.R"), str(safe), str(js)],
            check=True,
            capture_output=True,
        )
        sheets = readj(js)

    def value(k):
        return sheets["Table S" + k]["rows"]

    donors = {r[0] for r in value("1") if re.fullmatch(r"P\d+", str(r[0]))}
    exp = {r[0]: i for i, r in enumerate(value("3"), 1) if r[2] in ("CRC", "LM")}
    sc = {}
    for s in next(r for r in value("4") if r[0] == "Sample ID")[1:]:
        m = re.fullmatch(r"P(\d+)_(CRC|LM) organoid", s)
        assert m
        sc[m[2] + m[1]] = s
    out = []
    for i, row in enumerate(value("6"), 1):
        if not re.fullmatch(r"(?:CRC|LM)\d+", str(row[0])):
            continue
        line = row[0]
        donor = "P" + re.search(r"\d+", line)[0]
        assert donor in donors and line in exp and num(row[2])
        out.append(
            dict(
                donor=donor,
                pdo=line,
                site="primary_colorectal"
                if line.startswith("CRC")
                else "liver_metastasis",
                parent_IC50_uM=row[2],
                S6_row=i,
                S3_CMS_row=exp[line],
                S4_sc_library=sc.get(line, ""),
                expression_numeric_matrix_joined=0,
            )
        )
    distinct((v["pdo"] for v in out), "Fudan Mo")
    write(TAB / "fudan_mo_parent_keys.csv", out)
    return dict(
        parent_PDO=len(out),
        parent_donors=len({v["donor"] for v in out}),
        CMS_matches=len(exp.keys() & {v["pdo"] for v in out}),
        sc_libraries=len(sc),
        sc_donors=len({v["donor"] for v in out if v["S4_sc_library"]}),
        joined_public_expression=0,
    )


def he_fudan():
    w = workbook("PMC10239948", "*.xlsx")
    meta = {
        r[0]: (i, r[1], r[4])
        for i, r in enumerate(w["Table S2"].values, 1)
        if re.fullmatch(r"PDO\d+", str(r[0]))
    }
    out = []
    for i, r in enumerate(w["Table S3"].values, 1):
        if r[0] not in meta:
            continue
        j, donor, site = meta[r[0]]
        assert num(r[2])
        out.append(
            dict(
                donor=donor,
                pdo=r[0],
                site=site,
                IC50_CPT11_uM=r[2],
                S2_row=j,
                S3_row=i,
                public_expression_key="",
            )
        )
    w.close()
    distinct((r["pdo"] for r in out), "He drug IDs")
    write(TAB / "fudan_he_parent_keys.csv", out)
    return dict(
        phenotype_manifest=len(meta),
        parent_PDO=len(out),
        parent_donors=len({r["donor"] for r in out}),
        public_expression_join=0,
    )


def oncotrack():
    pm = "PMC5309787"
    w = workbook(pm, "*s3.xlsx")
    meta = {}
    donor = None
    sample = ""
    for i, r in enumerate(w.worksheets[0].values, 1):
        if num(r[0]):
            donor = int(r[0])
            sample = ""
        if r[1]:
            sample = str(r[1])
        if donor and r[3] and "CELL" in str(r[3]):
            meta[str(r[3]).strip()] = (donor, sample, i)
    w.close()
    w = workbook(pm, "*s11.xlsx")
    cov = {r[0] for r in w["NMF groups of PDO"].values if "CELL" in str(r[0])}
    w.close()
    w = workbook(pm, "*s16.xlsx")
    out = []
    for i, r in enumerate(w["PDO_Drug_Response"].values, 1):
        if str(r[2]).lower() != "irinotecan":
            continue
        assert r[1] in meta
        d, s, j = meta[r[1]]
        assert str(r[0]).split("_")[0] == str(d)
        out.append(
            dict(
                donor=d,
                drug_source_sample=r[0],
                pdo=r[1],
                manifest_source_sample=s,
                source_sample_consistent=int(r[0] == s),
                route="xenograft_before_culture" if "_XEN_" in r[1] else "direct",
                IC50_uM=r[3],
                author_category=r[5],
                author_Emax=r[6],
                Data1_row=j,
                Data14_row=i,
                has_public_NMF_label=int(r[1] in cov),
            )
        )
    distinct((v["pdo"] for v in out), "OncoTrack response")
    w.close()
    w = workbook(pm, "*s15.xlsx")
    data = list(w.worksheets[0].values)
    assert data[1][4] == "RPKM_151_MET_CELL1_unsorted"
    symbols = {r[1] for r in data[2:] if r[1] and num(r[4])}
    w.close()
    write(TAB / "oncotrack_parent_keys.csv", out)
    return dict(
        parent_lines=len(out),
        parent_donors=len({v["donor"] for v in out}),
        direct=sum(v["route"] == "direct" for v in out),
        via_xenograft=sum(v["route"] != "direct" for v in out),
        source_site_conflicts=sum(not v["source_sample_consistent"] for v in out),
        direct_NMF_matches=sum(
            v["has_public_NMF_label"] for v in out if v["route"] == "direct"
        ),
        author_NMF_matches=sum(v["has_public_NMF_label"] for v in out),
        public_complete_numeric_join=0,
        partial_D13_line="151_MET_CELL1",
        partial_D13_genes=len(symbols),
        partial_D13_line_tested=any(r["pdo"] == "151_MET_CELL1" for r in out),
        partial_D13_coverage={k: len(g & symbols) for k, g in gene_sets().items()},
    )


def oslo():
    pm = "PMC13293968"
    w = workbook(pm, "mmc3.xlsx")
    expr = w.active.values
    head = next(expr)
    line_ids = head[3:]
    distinct(line_ids, "RNA Data S2")
    first = next(expr)
    assert all(num(a) for a in first[3:])
    w.close()
    w = workbook(pm, "mmc8.xlsx")
    meta = {
        r[0]: (i, r[6], r[12], r[8])
        for i, r in enumerate(w.active.values, 1)
        if str(r[0]).startswith("Pt")
    }
    w.close()
    w = workbook(pm, "mmc6.xlsx")
    it = w.active.values
    cols = next(it)
    pos = cols.index("SN-38")
    drug = {
        r[0]: (i, r[pos], r[1])
        for i, r in enumerate(it, 2)
        if str(r[0]).startswith("Pt") and num(r[pos])
    }
    w.close()
    out = []
    for col, line in enumerate(line_ids, 4):
        # All IDs on this public RNA-seq axis are Pt<number>_t<lesion>, with no repeated-resection suffix.
        m = re.fullmatch(r"(Pt\d+)_t\d+", str(line))
        assert m and line in meta
        j, expr_p, screen_p, platform = meta[line]
        row, score, run = drug.get(line, ("", "", ""))
        out.append(
            dict(
                pdo=line,
                donor=m[1],
                expression_column=col,
                manifest_row=j,
                drug_row=row,
                SN38_author_score=score,
                screen_run=run,
                expr_passage=expr_p,
                drug_passage=screen_p,
                expr_platform=platform,
                same_recorded_passage=("yes" if expr_p == screen_p else "no")
                if expr_p and screen_p and row
                else "unknown",
                parent_irinotecan_measured=0,
            )
        )
    write(TAB / "oslo_SN38_keys.csv", out)
    q = [v for v in out if num(v["SN38_author_score"])]
    return dict(
        RNAseq_PDO=len(out),
        numeric_SN38_in_screen=len(drug),
        matched_SN38=len(q),
        matched_SN38_donors=len({v["donor"] for v in q}),
        same_recorded_passage=sum(v["same_recorded_passage"] == "yes" for v in q),
        unknown_passage=sum(v["same_recorded_passage"] == "unknown" for v in q),
        parent_single=0,
    )


def wu():
    (src,) = list((SRC / "PMC8934649").glob("*.zip"))
    with zipfile.ZipFile(src) as z:
        w = xl.load_workbook(
            io.BytesIO(z.read("Data S1 to S18.xlsx")), read_only=True, data_only=True
        )
        meta = list(w["Data S10"].values)
        a = list(w["Data S11"].values)
        counts = Counter((r[5], r[6]) for r in meta[2:])
        with zipfile.ZipFile(
            io.BytesIO(z.read("Grouped-seq gene expression data.zip"))
        ) as nested:
            (name,) = [
                x for x in nested.namelist() if x.startswith("modified/CRC1/Coldata")
            ]
            rows = list(
                csv.reader(
                    nested.read(name).decode("utf8").splitlines(), delimiter="\t"
                )
            )
            exp_counts = Counter((r[4], int(r[5])) for r in rows[1:])
            (matrix,) = [
                x for x in nested.namelist() if x.startswith("modified/CRC1/Normolized")
            ]
            with nested.open(matrix) as h:
                axis = h.readline().decode().strip().split("\t")
            assert set(axis) == {r[1] for r in rows[1:]} and len(axis) == len(rows) - 1
        rec = [
            dict(
                donor="CRC1",
                code="I",
                dose_index=k,
                concentration_nM=a[2][k],
                normalized_AB=a[3][k],
                wells_allocated=counts["I", k],
                endpoint_RNA_wells=exp_counts["I", k],
                expr_time_h=48,
            )
            for k in range(1, 9)
        ]
        w.close()
    assert all(v["wells_allocated"] == v["endpoint_RNA_wells"] for v in rec)
    write(TAB / "groupedseq_dose_counts.csv", rec)
    return dict(
        donors=1,
        concentrations=len(rec),
        irinotecan_wells=sum(r["wells_allocated"] for r in rec),
        endpoint_NC_wells=exp_counts["NC", 0],
        predose_RNA_wells=0,
        total_RNA_wells=len(axis),
    )


def pilot():
    manifest = read(PROJECT / "NEW/manifests/benchmark_PDAC_Krieger2021_pilot12.csv")
    r = read(
        PROJECT
        / "NEW/data/benchmark_candidates/PDAC_Krieger2021/derived_v2/measured_responses_pilot12.csv"
    )
    by = {v["pdo_id"]: v for v in manifest}
    sel = [x for x in r if x["drug"].lower() == "irinotecan"]
    distinct([v["pdo_id"] for v in sel], "Krieger")
    out = [
        dict(
            donor=by[v["pdo_id"]]["donor_id"],
            pdo=v["pdo_id"],
            source_expression=by[v["pdo_id"]]["source_id"],
            passage=by[v["pdo_id"]]["passage_match"],
            aliquot=by[v["pdo_id"]]["aliquot_match"],
            **v,
        )
        for v in sel
    ]
    write(TAB / "krieger_existing_parent.csv", out)
    trellis = read(
        PROJECT / "NEW/manifests/benchmark_GSE239386_measured_monoculture_gated.csv"
    )
    sn = [r for r in trellis if r["pubchem_cid"] == "104842"]
    write(TAB / "trellis_existing_SN38.csv", sn)
    return dict(
        Krieger_parent_lines=len(out),
        Krieger_donors=len({x["donor"] for x in out}),
        Trellis_SN38_rows=len(sn),
        Trellis_donors=len({x["donor_id"] for x in sn}),
        Trellis_doses=sorted({x["dose_nM"] for x in sn}),
        Trellis_times=sorted({x["time_h"] for x in sn}),
    )


if __name__ == "__main__":
    main_gate()
    r = {}
    for k, f in [
        ("Mo", mo_fudan),
        ("He", he_fudan),
        ("OncoTrack", oncotrack),
        ("Oslo", oslo),
        ("Grouped_seq", wu),
        ("existing", pilot),
    ]:
        r[k] = f()
        print(k, r[k], flush=True)
    savej(AUD / "alternative_counts.json", r)
