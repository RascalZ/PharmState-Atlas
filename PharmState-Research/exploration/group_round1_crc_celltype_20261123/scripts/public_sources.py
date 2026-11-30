"""Retrieve bounded public metadata for the GSE294559 label audit."""

import argparse
import csv
import hashlib
import json
import re
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path
from urllib.parse import quote
from xml.etree import ElementTree

import requests

OUT = Path(__file__).resolve().parents[1]
EVIDENCE = OUT / "evidence"
CHECKS = OUT / "checks"
OLD = OUT.parent / "r3_crc_irinotecan_celltypes_20261123"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
GIT = "https://api.github.com/repos/zhijunyuu/CRC"
PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
BIOSTUDIES = "https://www.ebi.ac.uk/biostudies/api/v1"
EGA = "https://metadata.ega-archive.org"
ZONE = timezone(timedelta(hours=8))
MB = 1024 ** 2
PAPER_IDS = {
    "li_PDO": "PMC9631073",
    "paneth_PDO": "PMC10770338",
    "olfm4_PDO": "PMC8072036",
    "splicing_CRC": "PMC9120198",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


class PublicAudit:
    def __init__(self, mode):
        self.mode = mode
        self.session = requests.Session()
        self.session.headers["User-Agent"] = "ODRP-CRC-public-metadata-audit/1.0"
        self.receipt = []
        self.previous = self.read_previous()

    @staticmethod
    def read_previous():
        path = CHECKS / "public_retrieval.json"
        if not path.is_file():
            return {}
        return {row["name"]: row for row in json.loads(path.read_text(encoding="utf-8"))}

    def fetch(self, name, url, limit):
        path = EVIDENCE / name
        old = self.previous.get(name)
        if self.mode != "refresh" and path.is_file() and old and old["requested_url"] == url:
            raw = path.read_bytes()
            if sha(raw) == old["sha256"]:
                self.receipt.append(old)
                return raw
        if self.mode == "offline" and old and old["requested_url"] == url:
            self.receipt.append(old)
            return None
        row = {
            "name": name,
            "requested_url": url,
            "fetched_beijing": datetime.now(ZONE).isoformat(timespec="seconds"),
            "final_url": "",
            "http_status": None,
            "last_modified": "",
            "etag": "",
            "bytes": 0,
            "sha256": "",
            "pagination_link": "",
            "status": "unavailable",
        }
        body = None
        if self.mode == "offline":
            row["status"] = "no_verified_local_cache"
        else:
            time.sleep(0.35)
            try:
                with self.session.get(url, timeout=(6, 16), stream=True) as response:
                    row.update(
                        http_status=response.status_code,
                        final_url=response.url,
                        last_modified=response.headers.get("Last-Modified", ""),
                        etag=response.headers.get("ETag", ""),
                        pagination_link=response.headers.get("Link", ""),
                    )
                    if response.status_code == 200:
                        chunks = bytearray()
                        for chunk in response.iter_content(128 * 1024):
                            chunks.extend(chunk)
                            if len(chunks) > limit:
                                row["status"] = "size_cap_reached"
                                break
                        else:
                            body = bytes(chunks)
                            path.write_bytes(body)
                            row.update(status="retrieved", bytes=len(body), sha256=sha(body))
                    else:
                        row["status"] = f"http_{response.status_code}"
            except requests.RequestException as error:
                row["status"] = type(error).__name__
        self.receipt.append(row)
        print(name, row["status"], row["bytes"], flush=True)
        return body

    def as_json(self, name, url):
        content = self.fetch(name, url, 3 * MB)
        try:
            return json.loads(content) if content is not None else None
        except json.JSONDecodeError:
            return None

    def author_git(self):
        branches = self.as_json("author_git_branches.json", GIT + "/branches?per_page=100")
        tags = self.as_json("author_git_tags.json", GIT + "/tags?per_page=100")
        commits = self.as_json("author_git_commits.json", GIT + "/commits?per_page=100")
        if not all(isinstance(payload, list) for payload in (branches, tags, commits)):
            return {"status": "could_not_check_all_endpoints"}
        versions = list(dict.fromkeys(
            [row["commit"]["sha"] for row in branches + tags] + [row["sha"] for row in commits]
        ))
        trees = []
        docs = {}
        for version in versions[:40]:
            assert re.fullmatch(r"[0-9a-f]{40}", version)
            payload = self.as_json(
                f"author_tree_{version[:12]}.json", GIT + f"/git/trees/{version}?recursive=1"
            )
            if payload is None or "tree" not in payload:
                trees.append({"sha": version, "status": "unavailable"})
                continue
            paths = [row["path"] for row in payload["tree"] if row["type"] == "blob"]
            for row in payload["tree"]:
                path = row["path"]
                if row["type"] == "blob" and (
                    path.lower() == "readme.md" or (path.startswith("figures/") and not Path(path).suffix)
                ):
                    assert re.fullmatch(r"[0-9a-f]{40}", row["sha"])
                    docs[row["sha"]] = {
                        "path": path, "sha": row["sha"], "bytes_in_tree": row["size"],
                        "reachable_commit": version,
                    }
            data_candidates = [
                path for path in paths
                if re.search(r"\.(rds|rda|rdata|rObj|h5ad|h5|loom|csv|tsv|xlsx|gz|parquet|zip|feather)$", path, re.I)
            ]
            trees.append({
                "sha": version,
                "paths": paths,
                "data_candidates": data_candidates,
                "truncated": payload["truncated"],
            })
        more_pages = [
            row["name"] for row in self.receipt
            if row["name"].startswith("author_git_") and 'rel="next"' in row["pagination_link"]
        ]
        selected_docs = []
        for checksum, file in list(docs.items())[:12]:
            archived_name = f"author_doc_{checksum[:12]}.txt"
            previous_blob_request = self.previous.get(f"author_doc_{checksum[:12]}.json")
            if previous_blob_request:
                self.receipt.append(previous_blob_request)
            version = file["reachable_commit"]
            source_path = quote(file["path"], safe="/")
            raw = self.fetch(
                archived_name, f"https://raw.githubusercontent.com/zhijunyuu/CRC/{version}/{source_path}", MB,
            )
            if raw is not None:
                header = f"blob {len(raw)}".encode("ascii") + bytes(1)
                assert hashlib.sha1(header + raw).hexdigest() == checksum
                content = raw.decode("utf-8", errors="replace")
                file["first_nonempty_line"] = next((line.strip() for line in content.splitlines() if line.strip()), "")
                file["urls"] = re.findall(r"https?://[^\s)>\]'\"#]+", content)
                file["raw_evidence"] = archived_name
            selected_docs.append(file)
        return {
            "branches": [branch["name"] for branch in branches],
            "tags": [tag["name"] for tag in tags],
            "default_history_commits": len(commits),
            "tree_limit": 40,
            "unfollowed_next_page": more_pages,
            "tree_search": trees,
            "readme_or_extensionless_docs_checked": selected_docs,
        }

    def papers(self):
        output = {}
        for key, pmc in PAPER_IDS.items():
            url = f"{PMC}/{pmc}/fullTextXML"
            name = f"{key}_{pmc}.xml"
            previous = self.previous.get(name)
            if self.mode != "refresh" and previous and previous["status"] != "retrieved":
                self.receipt.append(previous)
                raw = None
            else:
                raw = self.fetch(name, url, 4 * MB)
            if raw is None:
                raw = self.pmc_fallback(key, pmc)
            if raw is None:
                continue
            try:
                xml = ElementTree.fromstring(raw)
            except ElementTree.ParseError:
                continue
            topics = []
            for section in xml.iter("sec"):
                title = section.findtext("title", "")
                if re.search(r"(data|code)\s+(availability|and code)|availability of data", title, re.I):
                    topics.append(" ".join("".join(section.itertext()).split()))
            selected_paragraphs = []
            for paragraph in xml.findall(".//body//p") + xml.findall(".//back//p"):
                text = " ".join("".join(paragraph.itertext()).split())
                if re.search(r"\b(?:GSE|JGAS|HRA|DRA|PRJCA|EGAS|E-MTAB)\d{4,}\b", text):
                    selected_paragraphs.append(text)
            supplementary = []
            for media in xml.iter("supplementary-material"):
                files = [value for n in media.iter() for k, value in n.attrib.items() if k.endswith("}href")]
                supplementary.append({"id": media.attrib.get("id"), "files": files})
            output[key] = {
                "pmc": pmc,
                "availability_sections": topics,
                "accession_mentions": selected_paragraphs,
                "author_attachments": supplementary,
            }
        return output

    def pmc_fallback(self, key, pmc):
        base = "https://pmc-oa-opendata.s3.amazonaws.com/"
        index = self.fetch(f"{key}_{pmc}_s3_list.xml", base + f"?list-type=2&prefix={pmc}.", MB)
        if index is None:
            return None
        try:
            files = [node.text for node in ElementTree.fromstring(index).iter()
                     if node.tag.split("}")[-1] == "Key"]
        except ElementTree.ParseError:
            return None
        versions = []
        for name in files:
            match = re.fullmatch(rf"{pmc}\.(\d+)/{pmc}\.\1\.xml", name or "")
            if match:
                versions.append((int(match[1]), name))
        if versions:
            version, name = max(versions)
            return self.fetch(f"{key}_{pmc}_oa_v{version}.xml", base + name, 4 * MB)
        return None

    def secondary_archives(self):
        lookup = {}
        for name, query in (("accession", "GSE294559"), ("doi", "10.1002%2Fijc.70103")):
            key = f"biostudies_yu_{name}"
            result = self.as_json(key + ".json", f"{BIOSTUDIES}/search?query={query}&pageSize=10&page=1")
            lookup[key] = result
        for study in ("EGAS00001008067", "EGAS00001008110"):
            for suffix in ("", "/datasets"):
                key = study + ("_datasets" if suffix else "_public_record")
                lookup[key] = self.as_json(key + ".json", f"{EGA}/studies/{study}{suffix}")
        key = "EMTAB9659_record"
        lookup[key] = self.as_json(key + ".json", BIOSTUDIES + "/studies/E-MTAB-9659")
        return lookup

    def public_tissue_metadata(self):
        files = (
            ("GSE178nnn", "GSE178341", "GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz"),
            ("GSE178nnn", "GSE178341", "GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz"),
            ("GSE132nnn", "GSE132465", "GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz"),
        )
        for series, gse, name in files:
            self.fetch(name, f"{GEO}/{series}/{gse}/suppl/{name}", 10 * MB)

    def candidate_archives(self):
        self.fetch(
            "GSE261012_family.soft.gz", GEO + "/GSE261nnn/GSE261012/soft/GSE261012_family.soft.gz", MB,
        )
        self.fetch(
            "GSE199623_family.soft.gz", GEO + "/GSE199nnn/GSE199623/soft/GSE199623_family.soft.gz", MB,
        )
        self.fetch(
            "HRA001823_public_catalog.html", "https://ngdc.cncb.ac.cn/gsa-human/browse/HRA001823", 2 * MB,
        )


def main():
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--refresh", action="store_true")
    group.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    mode = "refresh" if args.refresh else "offline" if args.offline else "default"
    aud = PublicAudit(mode)
    results = {"author_git": aud.author_git(), "secondary_archives": aud.secondary_archives(), "papers": aud.papers()}
    aud.public_tissue_metadata()
    aud.candidate_archives()
    for target, value in (("public_retrieval.json", aud.receipt), ("public_structured_findings.json", results)):
        (CHECKS / target).write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (OLD / "tables/source_inventory.csv").open(encoding="utf-8-sig", newline="") as stream:
        previous = list(csv.DictReader(stream))
    (CHECKS / "old_source_inventory_receipt.json").write_text(
        json.dumps({
            "rows": len(previous),
            "path": str(OLD / "tables/source_inventory.csv"),
            "sha256": sha((OLD / "tables/source_inventory.csv").read_bytes()),
            "existing_evidence_ids": [row["source_id"] for row in previous],
            "exact_url_overlap_this_round": sorted(
                {row["source_url"] for row in previous} & {row["requested_url"] for row in aud.receipt}
            ),
        }, indent=2, ensure_ascii=False) + "\n", encoding="utf-8",
    )


if __name__ == "__main__":
    main()
