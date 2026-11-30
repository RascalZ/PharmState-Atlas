"""Fetch the two publication supplements and their public provenance only."""
import argparse
import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlsplit
import xml.etree.ElementTree as ET

import requests


ROOT = Path(__file__).resolve().parents[1]
PREV = ROOT.parent / "group_round1_crc_celltype_20261123"
SOURCES = ROOT / "sources"
LOG = ROOT / "checks" / "retrieval.json"
S3 = "https://pmc-oa-opendata.s3.amazonaws.com/"
VERSION = "PMC9631073.1"
STEM = "ADVS-9-2204097-"
SUPPLEMENTS = [STEM + "s001.pdf", STEM + "s002.xls"]
AUTHORS_XML = PREV / "evidence" / "li_PDO_PMC9631073_oa_v1.xml"
ARCHIVE_LIST = PREV / "evidence" / "li_PDO_PMC9631073_s3_list.xml"
SOURCE_URLS = {
    "ADVS-9-2204097-g006.jpg": S3 + VERSION + "/" + STEM + "g006.jpg",
    "biostudies.json": "https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC9631073",
    "publisher.html": "https://advanced.onlinelibrary.wiley.com/doi/10.1002/advs.202204097",
    "wes_biosample.html": "https://ngdc.cncb.ac.cn/biosample/browse/SAMC2014186",
    "cncb_bioproject.html": "https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA007901",
    "project_gsa.json": "https://ngdc.cncb.ac.cn/gsa-human/hra/getAjax/searchByPrjAccession?prjAccession=PRJCA007901",
    "project_omix.json": "https://ngdc.cncb.ac.cn/omix/searchByPrjAccession?prjAccession=PRJCA007901",
}
MTIME = "%Y-%m-%dT%H:%M:%S%z"


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def archive_rows():
    root = ET.parse(ARCHIVE_LIST)
    nodes = root.findall(".//{*}Contents")
    assert len(nodes) == int(root.findtext("{*}KeyCount"))
    assert root.findtext("{*}IsTruncated") == "false"
    return {
        node.findtext("{*}Key"): (int(node.findtext("{*}Size")), node.findtext("{*}ETag").strip('"'))
        for node in nodes
    }


def jats_supplements():
    xl = "{http://www.w3.org/1999/xlink}href"
    return [node.attrib[xl] for node in ET.parse(AUTHORS_XML).findall(".//supplementary-material/media")]


def fetch(session, name, url, cap):
    row = {"filename": name, "requested_url": url, "fetched_utc": datetime.now(timezone.utc).strftime(MTIME)}
    try:
        with session.get(url, timeout=(8, 20), stream=True) as response:
            row.update(http=response.status_code, final_host=urlsplit(response.url).hostname,
                       content_type=response.headers.get("Content-Type"))
            payload = bytearray()
            for block in response.iter_content(65536):
                payload.extend(block)
                if len(payload) > cap:
                    raise ValueError("size limit")
            data = bytes(payload)
            response.raise_for_status()
            if name == "publisher.html" and not all(s in data for s in (b"advs4497-sup-0001", b"advs4497-sup-0002")):
                raise ValueError("attachment listing not present in this response")
            if name == "wes_biosample.html" and (b"SAMC2014186" not in data or b"WES" not in data):
                raise ValueError("WES sample record missing in this response")
            if name == "cncb_bioproject.html":
                title = re.search(rb"<title[^>]*>([^<]*)</title>", data, re.I)
                row["response_title"] = title[1].decode("utf-8", errors="replace").strip() if title else None
                if b"PRJCA007901" not in data or b"colorectal" not in data.lower():
                    raise ValueError("BioProject identification and study title could not both be verified")
            if name == "biostudies.json" and json.loads(data).get("accno") != "S-EPMC9631073":
                raise ValueError("unexpected BioStudies accession")
            if name.startswith("project_"):
                payload = json.loads(data)
                list_key = "listHras" if name == "project_gsa.json" else "listOmix"
                if int(payload["totalCount"]) != len(payload.get(list_key) or []):
                    raise ValueError("catalogue list incomplete")
            path = SOURCES / name
            if name in SUPPLEMENTS or name == STEM + "g006.jpg":
                size, etag = archive_rows()[VERSION + "/" + name]
                assert size == len(data) and hashlib.md5(data).hexdigest() == etag
            tmp = path.with_suffix(path.suffix + ".partial")
            tmp.write_bytes(data)
            tmp.replace(path)
            row.update(status="saved", byte_count=len(data), sha256=digest(data))
    except (OSError, requests.RequestException, ValueError) as exc:
        row.update(status="unavailable", error_type=type(exc).__name__, error=str(exc)[:220])
    return row


def verify(log):
    archive = archive_rows()
    assert sorted(jats_supplements()) == SUPPLEMENTS
    figure4 = next(f for f in ET.parse(AUTHORS_XML).findall(".//fig") if f.findtext("label") == "Figure 4")
    assert figure4.find("graphic").get("{http://www.w3.org/1999/xlink}href") == STEM + "g006.jpg"
    assert sorted(key.rsplit("/", 1)[-1] for key in archive if key.startswith(VERSION + "/" + STEM + "s")) == SUPPLEMENTS
    for item in log["requests"]:
        if item["status"] == "saved":
            data = (SOURCES / item["filename"]).read_bytes()
            assert digest(data) == item["sha256"] and len(data) == item["byte_count"]
    for name in [*SUPPLEMENTS, STEM + "g006.jpg"]:
        row = next(r for r in log["requests"] if r["filename"] == name)
        assert row["status"] == "saved", row
        data = (SOURCES / name).read_bytes()
        size, etag = archive[VERSION + "/" + name]
        assert size == len(data) and hashlib.md5(data).hexdigest() == etag
    for file, path in ((AUTHORS_XML.name, AUTHORS_XML), (ARCHIVE_LIST.name, ARCHIVE_LIST)):
        assert log["round1_inputs"][file] == digest(path.read_bytes())
    print("PMC article manifest and both supplement sizes, ETags and SHA-256 verified.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh", action="store_true", help="fetch the public files again; default verifies offline")
    parser.add_argument("--only", choices=SOURCE_URLS, nargs="+", help="refresh selected files in an existing receipt")
    args = parser.parse_args()
    if args.only and (not args.refresh or not LOG.exists()):
        parser.error("--only requires --refresh and an existing receipt")
    if not args.refresh:
        verify(json.loads(LOG.read_text(encoding="utf-8")))
        return
    session = requests.Session()
    session.headers["User-Agent"] = "PDO-publication-supplement-audit/1.0 (public metadata and OA supplements)"
    log = {"article": VERSION, "archive_list_url": S3 + "?list-type=2&prefix=PMC9631073.",
           "jats_url": S3 + VERSION + "/" + VERSION + ".xml",
           "round1_inputs": {p.name: digest(p.read_bytes()) for p in (AUTHORS_XML, ARCHIVE_LIST)}, "requests": []}
    previous = {}
    if LOG.exists():
        previous = {row["filename"]: row for row in json.loads(LOG.read_text(encoding="utf-8"))["requests"]}
    sources = {name: S3 + VERSION + "/" + name for name in SUPPLEMENTS}
    for name, url in {**sources, **SOURCE_URLS}.items():
        if args.only and name not in args.only:
            if name in previous:
                log["requests"].append(previous[name])
            continue
        item = fetch(session, name, url, 4_000_000)
        earlier = previous.get(name, {})
        if item["status"] != "saved" and earlier.get("status") == "saved":
            if earlier["sha256"] == digest((SOURCES / name).read_bytes()):
                refreshed = item
                item = dict(earlier)
                item["latest_unsuccessful_refresh"] = refreshed
        log["requests"].append(item)
    LOG.write_text(json.dumps(log, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for r in log["requests"]:
        print(r["filename"], r["status"], r.get("byte_count", r.get("error")))
    verify(log)


if __name__ == "__main__":
    main()
