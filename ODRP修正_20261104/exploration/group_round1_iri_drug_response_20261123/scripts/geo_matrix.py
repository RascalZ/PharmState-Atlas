"""Retrieve the processed array matrix and GPL annotation, with checksums."""

from common import *


def main():
    main_gate()
    base = "https://ftp.ncbi.nlm.nih.gov/geo"
    targets = [
        (
            "GSE64392_series_matrix.txt.gz",
            "series/GSE64nnn/GSE64392/matrix/GSE64392_series_matrix.txt.gz",
        ),
        ("GPL16686.annot.gz", "platforms/GPL16nnn/GPL16686/annot/GPL16686.annot.gz"),
        (
            "GPL16686_family.soft.gz",
            "platforms/GPL16nnn/GPL16686/soft/GPL16686_family.soft.gz",
        ),
    ]
    from concurrent.futures import ThreadPoolExecutor

    def get(item):
        name, rel = item
        p = fetch(
            "geo/" + name,
            [
                base + "/" + rel,
                "https://www.ncbi.nlm.nih.gov/geo/download/?acc="
                + name.split("_")[0].split(".")[0]
                + "&format=file&file="
                + urllib.parse.quote(name),
            ],
            cap=80_000_000,
        )
        if p:
            with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
                assert f.readline()
        return bool(p)

    with ThreadPoolExecutor(3) as pool:
        print(list(pool.map(get, targets)))


if __name__ == "__main__":
    main()
