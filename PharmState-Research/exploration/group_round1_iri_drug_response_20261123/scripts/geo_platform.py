"""Stream only the GPL platform record, without loading the entire GEO family."""

from common import *


def main():
    main_gate()
    name = "geo/GPL16686.self_data.soft.gz"
    dest = SRC / name
    receipt = dest.with_name(dest.name + ".receipt.json")
    if dest.exists() and receipt.exists():
        assert hash_file(dest) == readj(receipt)["sha256"]
        return
    url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL16686&targ=self&form=text&view=data"
    req = urllib.request.Request(
        url, headers={"User-Agent": "PDO-Eligibility-Research/1.0"}
    )
    deflate = dest.with_suffix(".part")
    h = hashlib.sha256()
    n = 0
    with (
        urllib.request.urlopen(req, timeout=120) as src,
        deflate.open("wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out,
    ):
        while chunk := src.read(262144):
            n += len(chunk)
            h.update(chunk)
            out.write(chunk)
    with gzip.open(deflate, "rt", encoding="utf-8", errors="replace") as f:
        assert f.readline().strip() == "^PLATFORM = GPL16686"
    deflate.replace(dest)
    savej(
        receipt,
        dict(
            at=now(),
            url=url,
            status=200,
            encoding="lossless gzip of original response",
            http_body_bytes=n,
            http_body_sha256=h.hexdigest(),
            **artifact(dest),
        ),
    )


if __name__ == "__main__":
    main()
