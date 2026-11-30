"""Retrieve only the cited method and named publication/plate archives. No expression files."""
import argparse
import hashlib
import json
import time
import xml.etree.ElementTree as ET
import zipfile
from ftplib import FTP, Error as FTPError
from datetime import datetime, timezone
from io import BytesIO
from pathlib import Path
from urllib.parse import urlsplit

import requests


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "sources"
LOG = ROOT / "checks/public_retrieval.json"
S3 = "https://pmc-oa-opendata.s3.amazonaws.com/"
BS = "https://www.ebi.ac.uk/biostudies"
BIOS = BS + "/api/v1/studies/"
ELS = "https://ars.els-cdn.com/content/image/1-s2.0-S0092867415003736-"
DOC = "NIHMS82103-supplement-supp_info_biobank.docx"
FTPDIR = "ftp://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/276/S-EPMC6428276/Files/"
TARGETS = {
    "public_archive_2015.json": [BIOS + "S-EPMC6428276"],
    "study_info_2015.json": [BIOS + "S-EPMC6428276/info"],
    "public_archive_garnett.json": [BIOS + "S-EPMC3349233"],
    "garnett_2012.xml": [S3 + "PMC3349233.1/PMC3349233.1.xml",
                         "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3349233/fullTextXML"],
    "garnett_package_list.xml": [S3 + "?list-type=2&prefix=PMC3349233."],
    "garnett_supp1.pdf": [S3 + "PMC3349233.1/NIHMS47188-supplement-1.pdf"],
    "garnett_supp2.pdf": [S3 + "PMC3349233.1/NIHMS47188-supplement-2.pdf"],
    "cell_2015_extended.pdf": [ELS + "mmc7.pdf"],
    "validation_table_S5.xlsx": [ELS + "mmc6.xlsx"],
    "biostudies_S2.xlsx": [FTPDIR + "NIHMS82103-supplement-Supp_Table_S2.xlsx"],
    "biostudies_S5.xlsx": [FTPDIR + "NIHMS82103-supplement-Supp_Table_S5.xlsx"],
    "biostudies_S6.xlsx": [FTPDIR + "NIHMS82103-supplement-Table_S6.xlsx",
                          BS + "/files/S-EPMC6428276/NIHMS82103-supplement-Table_S6.xlsx",
                          "https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/276/S-EPMC6428276/Files/NIHMS82103-supplement-Table_S6.xlsx"],
    "gdsc_repo.json": ["https://api.github.com/repos/CancerRxGene/gdscIC50"],
    "gdsc_readme.txt": ["https://raw.githubusercontent.com/CancerRxGene/gdscIC50/master/README.md"],
    "methods_2015.docx": [FTPDIR + DOC, "https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/276/S-EPMC6428276/Files/" + DOC,
                          BS + "/files/S-EPMC6428276/" + DOC,
                          "https://ftp.ebi.ac.uk/biostudies/fire/S-EPMC/276/S-EPMC6428276/Files/" + DOC],
}


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def validate(name, blob):
    if name.endswith(".json"):
        data = json.loads(blob)
        if name.startswith("public_archive"):
            assert data["accno"] in ("S-EPMC6428276","S-EPMC3349233")
    elif name.endswith(".xml"):
        root = ET.fromstring(blob)
        assert root.tag in ("article", "{http://s3.amazonaws.com/doc/2006-03-01/}ListBucketResult")
    elif name.endswith(".docx"):
        with zipfile.ZipFile(BytesIO(blob)) as z:
            assert "word/document.xml" in z.namelist()
    elif name.endswith(".xlsx"):
        with zipfile.ZipFile(BytesIO(blob)) as z:
            assert "xl/workbook.xml" in z.namelist()
    elif name.endswith(".pdf"):
        assert blob.startswith(b"%PDF-")
    elif name.endswith(".R"):
        assert b"function" in blob and b"<!DOCTYPE" not in blob[:100]
    elif name == "gdsc_readme.txt":
        assert b"Vis" in blob and b"non-linear mixed effects" in blob
    else:
        raise ValueError("unsupported content type")


def download(session, url, row):
    limit = 25_000_000
    data = bytearray()
    def add(block):
        data.extend(block)
        if len(data) > limit:
            raise ValueError("file larger than retrieval contract")
    if url.startswith("ftp://"):
        target = urlsplit(url)
        assert target.hostname == "ftp.ebi.ac.uk"
        with FTP(target.hostname, timeout=12) as ftp:
            ftp.login()
            ftp.voidcmd("TYPE I")
            size = ftp.size(target.path)
            assert size is not None and size <= limit
            ftp.retrbinary("RETR " + target.path, add, blocksize=65536)
            assert len(data) == size
            row.update(transfer="anonymous FTP", server_byte_count=size)
    else:
        with session.get(url, stream=True, timeout=(6,15)) as resp:
            row.update(http=resp.status_code, content_type=resp.headers.get("Content-Type"))
            resp.raise_for_status()
            for part in resp.iter_content(65536):
                add(part)
    return bytes(data)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--only", nargs="+", choices=TARGETS)
    args = parser.parse_args()
    records = json.loads(LOG.read_text(encoding="utf-8")) if LOG.exists() else {}
    session = requests.Session()
    session.headers["User-Agent"] = "PDO-public-endpoint-audit/1.0"
    for name in args.only or TARGETS:
        path = SRC / name
        old = records.get(name, {})
        if args.refresh:
            attempts = []
            saved = None
            for url in TARGETS[name]:
                row = {"url": url, "utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
                try:
                    blob = download(session, url, row)
                    validate(name, blob)
                    tmp = path.with_suffix(path.suffix + ".partial")
                    tmp.write_bytes(blob)
                    tmp.replace(path)
                    saved = {"status": "verified_public_file", "bytes": len(blob), "sha256": sha(blob)}
                    attempts.append(row)
                    break
                except (OSError, FTPError, EOFError, ValueError, AssertionError, KeyError, zipfile.BadZipFile, ET.ParseError) as error:
                    row.update(failure=type(error).__name__, message=str(error)[:220])
                    attempts.append(row)
                time.sleep(0.35)
            if saved:
                records[name] = {**saved, "requests": attempts}
            elif old.get("status") == "verified_public_file" and sha(path.read_bytes()) == old["sha256"]:
                records[name] = {**old, "last_unsuccessful_refresh": attempts}
            else:
                records[name] = {"status": "unavailable_from_attempted_routes", "requests": attempts}
            LOG.write_text(json.dumps(records, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        record = records[name]
        if record["status"] == "verified_public_file":
            data = path.read_bytes()
            validate(name, data)
            assert sha(data) == record["sha256"]
        print(name, record["status"], record.get("bytes", ""))


if __name__ == "__main__":
    main()
