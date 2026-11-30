from common import *
from concurrent.futures import ThreadPoolExecutor
import zipfile, io


def getxml(pmc):
    f = fetch(
        pmc + ".xml",
        [S3 + f"/{pmc}.1/{pmc}.1.xml", EPMC + "/" + pmc + "/fullTextXML"],
        "xml",
    )
    return f


def from_s3(pmc, names):
    for name in names:
        k = name.rsplit(".", 1)[-1]
        fetch(pmc + "/" + name, S3 + "/" + pmc + ".1/" + name, k, cap=95_000_000)


def geo(acc):
    query = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?" + urllib.parse.urlencode(
        dict(acc=acc, targ="self", form="text", view="full")
    )
    return fetch("geo/" + acc + "_series.soft.txt", query, "geo")


def cell2015():
    pmc = "PMC6428276"
    name = "NIHMS82103-supplement-Supp_Table_S2.xlsx"
    where = SRC / pmc / name
    receipt = where.with_name(where.name + ".receipt.json")
    if where.exists() and receipt.exists():
        assert hash_file(where) == readj(receipt)["sha256"]
        return
    f = fetch(
        "wetering_europe.zip",
        [
            EPMC + "/" + pmc + "/supplementaryFiles",
            "https://europepmc.org/articles/" + pmc + "/supplementaryFiles",
        ],
        "zip",
        cap=75_000_000,
    )
    if f:
        with zipfile.ZipFile(f) as z:
            for n in z.namelist():
                if n.rsplit("/", 1)[-1] == name:
                    where.parent.mkdir(exist_ok=True)
                    where.write_bytes(z.read(n))
                    savej(
                        receipt,
                        dict(
                            at=now(),
                            url=readj(f.with_name(f.name + ".receipt.json"))["url"],
                            member=n,
                            archive_sha256=hash_file(f),
                            **artifact(where),
                        ),
                    )
                    return
    urls = [
        "https://www.ebi.ac.uk/europepmc/articles/" + pmc + "/bin/" + name,
        "https://europepmc.org/articles/" + pmc + "/bin/" + name,
        "https://pmc.ncbi.nlm.nih.gov/articles/instance/6428276/bin/" + name,
        "https://ars.els-cdn.com/content/image/1-s2.0-S0092867415003736-mmc3.xlsx",
    ]
    fetch(pmc + "/" + name, urls, "xlsx")


def main():
    main_gate()
    for a in ["GSE64392", "GSE145356", "GSE294511", "GSE312260", "GSE171681"]:
        geo(a)


if __name__ == "__main__":
    main_gate()
    args = sys.argv[1:]
    if not args or "sources" in args:
        jobs = [
            (
                "PMC10518256",
                ["43018_2023_628_MOESM17_ESM.xlsx", "43018_2023_628_MOESM9_ESM.xlsx"],
            ),
            ("PMC10239948", ["Table1.xlsx"]),
            (
                "PMC5309787",
                [
                    "ncomms14262-s3.xlsx",
                    "ncomms14262-s11.xlsx",
                    "ncomms14262-s15.xlsx",
                    "ncomms14262-s16.xlsx",
                ],
            ),
        ]
        with ThreadPoolExecutor(3) as ex:
            list(ex.map(lambda q: from_s3(*q), jobs))
        with ThreadPoolExecutor(3) as ex:
            list(
                ex.map(
                    getxml,
                    [
                        "PMC5309787",
                        "PMC13059402",
                        "PMC12629783",
                        "PMC9357072",
                        "PMC10783557",
                        "PMC11739105",
                        "PMC13484197",
                    ],
                )
            )
    if not args or "geo" in args:
        main()
    if not args or "wetering" in args:
        cell2015()
