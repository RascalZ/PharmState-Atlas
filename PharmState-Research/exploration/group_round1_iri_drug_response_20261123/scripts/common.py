"""Local, read-only inputs and reproducible public-source receipts."""

from pathlib import Path
from datetime import datetime, timezone, timedelta
import csv, datetime as dt, gzip, hashlib, json, os, re, ssl, sys, time, urllib.error, urllib.parse, urllib.request
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
REPAIR = ROOT.parents[1]
PROJECT = REPAIR.parent
SRC = ROOT / "sources"
TAB = ROOT / "tables"
AUD = ROOT / "audit"
for d in (SRC, TAB, AUD):
    d.mkdir(exist_ok=True, parents=True)


def now():
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def hash_file(p):
    with Path(p).open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def readj(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))


def savej(p, v):
    Path(p).write_text(
        json.dumps(v, ensure_ascii=False, indent=2, default=str) + "\n",
        encoding="utf-8",
    )


def write(p, rows, fields=None):
    rows = list(rows)
    with Path(p).open("w", encoding="utf-8-sig", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields or list(rows[0]), extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read(p):
    with Path(p).open(encoding="utf-8-sig", newline="") as h:
        return list(csv.DictReader(h))


def artifact(p):
    return dict(
        path=Path(p).resolve().relative_to(PROJECT).as_posix(),
        bytes=Path(p).stat().st_size,
        sha256=hash_file(p),
    )


def plain(el):
    return " ".join("".join(el.itertext()).split()) if el is not None else ""


def fetch(name, urls, kind=None, cap=65_000_000):
    dest = SRC / name
    dest.parent.mkdir(exist_ok=True, parents=True)
    receipt = dest.with_name(dest.name + ".receipt.json")
    if dest.exists() and receipt.exists():
        q = readj(receipt)
        assert hash_file(dest) == q["sha256"]
        return dest
    failures = []
    for url in urls if isinstance(urls, (tuple, list)) else [urls]:
        tmp = dest.with_suffix(dest.suffix + ".part")
        try:
            req = urllib.request.Request(
                url,
                headers={
                    "User-Agent": "PDO-Eligibility-Research/1.0 (public metadata and author supplements)"
                },
            )
            with urllib.request.urlopen(req, timeout=45) as res, tmp.open("wb") as out:
                if int(res.headers.get("Content-Length") or 0) > cap:
                    raise ValueError("bounded intake size exceeded")
                cnt = 0
                while chunk := res.read(256 * 1024):
                    cnt += len(chunk)
                    if cnt > cap:
                        raise ValueError("bounded intake size exceeded")
                    out.write(chunk)
                content_type = res.headers.get("Content-Type")
                last = res.headers.get("Last-Modified")
                status = res.status
            if kind == "xml":
                ET.parse(tmp)
            if kind in ("zip", "xlsx"):
                import zipfile

                if not zipfile.is_zipfile(tmp):
                    raise ValueError("not a source zip file")
            if kind == "xls":
                if tmp.open("rb").read(8) != bytes.fromhex("d0cf11e0a1b11ae1"):
                    raise ValueError("not a binary Excel file")
            if kind == "pdf" and tmp.open("rb").read(5) != b"%PDF-":
                raise ValueError("not PDF")
            if kind == "json":
                readj(tmp)
            if kind == "geo" and not tmp.read_text(
                encoding="utf-8-sig"
            ).lstrip().startswith(("^SERIES", "^SAMPLE")):
                raise ValueError("not SOFT metadata")
            tmp.replace(dest)
            rec = dict(
                at=now(),
                url=url,
                status=status,
                content_type=content_type,
                last_modified=last,
                earlier_errors=failures,
                **artifact(dest),
            )
            savej(receipt, rec)
            return dest
        except Exception as exc:
            if tmp.is_file():
                tmp.unlink()
            failures.append(dict(url=url, error=str(exc)))
    savej(
        dest.with_name(dest.name + ".unavailable.json"),
        dict(time=now(), attempts=failures),
    )
    return None


S3 = "https://pmc-oa-opendata.s3.amazonaws.com"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"


def article(pmc):
    return fetch(
        pmc + ".xml",
        [
            f"{EPMC}/{pmc}/fullTextXML",
            f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML?format=xml",
            f"{S3}/{pmc}.1/{pmc}.1.xml",
        ],
        "xml",
    )


def s3_list(pmc):
    f = fetch(
        pmc + "_object_list.xml",
        S3 + "/?" + urllib.parse.urlencode({"list-type": "2", "prefix": pmc + "."}),
        "xml",
    )
    if not f:
        return []
    return [
        (el.findtext("{*}Key"), int(el.findtext("{*}Size")))
        for el in ET.parse(f).findall(".//{*}Contents")
    ]


def main_gate():
    r = readj(REPAIR / "current_repair_release.json")
    assert (
        r["scientific_method_gate"] == "HOLD_FOR_SCIENTIFIC_VALIDATION"
        and not r["allow_full_scientific_analysis"]
    )
    return r
