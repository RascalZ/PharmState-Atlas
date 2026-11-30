"""Versioned HuGene 2.0 ST cluster-to-Entrez annotation; no package installation."""

from common import *
import tarfile, shutil


def main():
    main_gate()
    package = "hugene20sttranscriptcluster.db_8.8.0.tar.gz"
    roots = [
        "https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.20/data/annotation/src/contrib/",
        "https://bioconductor.org/packages/3.20/data/annotation/src/contrib/",
    ]
    dest = fetch("annotation/" + package, [u + package for u in roots], cap=85_000_000)
    assert dest, "Missing expression-platform annotation package"
    member = (
        "hugene20sttranscriptcluster.db/inst/extdata/hugene20sttranscriptcluster.sqlite"
    )
    output = dest.parent / "hugene20sttranscriptcluster.sqlite"
    with (
        tarfile.open(dest) as t,
        t.extractfile(member) as src,
        output.open("wb") as out,
    ):
        shutil.copyfileobj(src, out)
    savej(
        output.with_name(output.name + ".derivation.json"),
        dict(member=member, archive=artifact(dest), **artifact(output)),
    )


if __name__ == "__main__":
    main()
