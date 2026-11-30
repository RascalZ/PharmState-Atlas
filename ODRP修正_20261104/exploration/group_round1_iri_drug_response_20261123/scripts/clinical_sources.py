from other_sources import *
from inspect_primary import workbook


def collect():
    from icr import main as source

    source()
    fetch(
        "PMC6112415/ICR_supplemental_methods.pdf",
        "https://repository.icr.ac.uk/server/api/core/bitstreams/dbb2647a-ff3f-4a76-9856-c502adf00a40/content",
        "pdf",
    )
    fetch(
        "geo/GSE108391_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108391/matrix/GSE108391_series_matrix.txt.gz",
    )


def icr_keys():
    g = SRC / "geo/GSE108391_series_matrix.txt.gz"
    w = workbook("PMC6112415", "*.xlsx")
    tab = [
        (i, r)
        for i, r in enumerate(w["Table S1"].values, 1)
        if r[2] in ("PROSPECT-C", "PROSPECT-R", "FOrMAT")
    ]
    w.close()
    fields = {}
    with gzip.open(g, "rt", encoding="utf8") as h:
        for r in csv.reader(h, delimiter="\t"):
            if r and r[0].startswith("!Sample_"):
                fields.setdefault(r[0], []).append(r[1:])
    passage = next(
        t
        for t in fields["!Sample_characteristics_ch1"]
        if t[0].startswith("passage #:")
    )
    names = fields["!Sample_title"][0]
    gsm = fields["!Sample_geo_accession"][0]
    panelB = {"R-006", "R-010", "R-011 BL"}
    # Panel A identifiers of the five RNA lines, manually read from the primary Fig S9A (PDF p33).
    panelA_RNA = {"C-003", "R-005", "R-008", "F-013", "F-015"}
    out = []
    for t, g, p in zip(names, gsm, passage, strict=True):
        m = re.search(r"\((\d{4}-\d+)_p\.(\d+)\)", t)
        assert m and p.endswith(m[2])
        matches = [(i, r) for i, r in tab if r[1] == m[1]]
        assert len(matches) == 1
        i, r = matches[0]
        assert r[0] in panelA_RNA
        out.append(
            dict(
                gsm=g,
                geo_title=t,
                sample_native=m[1],
                passage=int(m[2]),
                source_S1_row=i,
                figure_line=r[0],
                diagnosis=r[3],
                patient_clinical_time=r[5],
                one_dose_heatmap=1,
                lower_dose_panel=int(r[0] in panelB),
            )
        )
    assert (
        len(set(r["figure_line"] for r in out)) == 5
        and sum(r["lower_dose_panel"] for r in out) == 0
    )
    write(TAB / "icr_passage_and_drug_keys.csv", out)


def formal_index():
    # Study-specific accession lookups for Mo, whose paper says data are available on request.
    # The returned search counts concern these queries only. They do not establish global absence.
    for db in ["gds", "bioproject"]:
        query = '("Patient-Derived Organoids from Colorectal Cancer with Paired Liver Metastasis" OR "10.1002/advs.202204097" OR "36058001"[All Fields])'
        uri = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
            + urllib.parse.urlencode(dict(db=db, term=query, retmode="json", retmax=25))
        )
        p = fetch("literature/Mo_" + db + "_public_search.json", uri, "json")
        if p:
            ids = readj(p)["esearchresult"]["idlist"]
            esum = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
                + urllib.parse.urlencode(dict(db=db, id=",".join(ids), retmode="json"))
            )
            fetch("literature/Mo_" + db + "_returned_records.json", esum, "json")
    geo("GSE148918")
    p = "PMC13492355"
    # The full-text article was also reviewed in the publisher/PMC web index.
    fetch(
        "literature/" + p + "_bioc.xml",
        "https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_xml/"
        + p
        + "/unicode",
        "xml",
    )


def jiangsu(allow_network):
    dest = SRC / "PMC13492355/article_pmc.html"
    rec = dest.with_name(dest.name + ".receipt.json")
    url = "https://pmc.ncbi.nlm.nih.gov/articles/PMC13492355/"
    if dest.exists() and rec.exists():
        assert hash_file(dest) == readj(rec)["sha256"]
    else:
        if not allow_network:
            raise FileNotFoundError("Missing Jiangsu article cache; use -FetchMissing")
        req = urllib.request.Request(
            url, headers={"User-Agent": "PDO-Eligibility-Research/1.0"}
        )
        with urllib.request.urlopen(req, timeout=30) as h:
            data = h.read()
            assert b"JS44X3" in data and b"All six organoid" in data
        dest.parent.mkdir(exist_ok=True)
        dest.write_bytes(data)
        savej(
            rec,
            dict(
                at=now(),
                url=url,
                status=200,
                content_type="text/html",
                **artifact(dest),
            ),
        )
    t = dest.read_text(encoding="utf8")
    assert "All six organoid" in t and "raltitrexed" in t.lower()


if __name__ == "__main__":
    main_gate()
    if "--acquire" in sys.argv:
        collect()
        formal_index()
    jiangsu("--acquire" in sys.argv)
    icr_keys()
