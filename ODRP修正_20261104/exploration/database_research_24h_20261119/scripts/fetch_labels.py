from pathlib import Path
import csv
import hashlib
import io
import json
import time
import urllib.request
from datetime import datetime, timezone

TASK = Path(__file__).resolve().parents[1]
REPAIR = TASK.parents[1]
HANDOFF = REPAIR / "progress" / "database_research_24h_handoff_20261119"
HERE = TASK / "inputs" / "hcmi_figshare_v3"
HERE.mkdir(exist_ok=True)
RECEIPT = TASK / "checks" / "hcmi_download.json"

def retrieve(url, limit, timeout=35):
    request = urllib.request.Request(url, headers={"User-Agent": "ODRP-Research/2026 (public data verification)"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        content = response.read(limit + 1)
    if len(content) > limit:
        raise ValueError("Response exceeded expected size")
    return content

def atomic_bytes(path, content):
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_bytes(content)
    tmp.replace(path)

with (HANDOFF / "HCMI_Figshare_v3_四份状态表入口.tsv").open(encoding="utf-8-sig", newline="") as f:
    targets = list(csv.DictReader(f, delimiter="\t"))
receipt = {"time_utc": datetime.now(timezone.utc).isoformat(), "version": 3, "files": []}
meta_url = "https://api.figshare.com/v2/articles/28410485/versions/3"
receipt["api"] = meta_url
try:
    meta = retrieve(meta_url, 1_000_000, timeout=20)
    record = json.loads(meta)
    if record.get("version") != 3:
        raise ValueError("Unexpected Figshare version")
    listing = {str(x["id"]): x for x in record["files"]}
    for target in targets:
        file = listing[target["file_id"]]
        observed = (file["name"], file["size"], file["computed_md5"])
        expected = (target["figshare_filename"], int(target["bytes"]), target["publisher_md5"])
        if observed != expected:
            raise ValueError(f"Version record file tuple conflict for {file['id']}")
    atomic_bytes(HERE / "figshare_article_v3.json", meta)
    receipt["license"] = record.get("license")
    receipt["title"] = record.get("title")
    receipt["version_index_verified"] = True
except Exception as error:
    receipt["api_error"] = str(error)
    receipt["version_index_verified"] = False
for t in targets:
    filename = t["figshare_filename"]
    path = HERE / filename
    expected_size = int(t["bytes"])
    expected_md5 = t["publisher_md5"]
    item = {**t, "attempts": []}
    urls = [
        t["download_url"],
        f"https://api.figshare.com/v2/file/download/{t['file_id']}",
        f"https://ndownloader.figshare.com/files/{t['file_id']}?download=1",
        f"https://figshare.com/ndownloader/files/{t['file_id']}",
    ]
    for url in urls:
        try:
            content = path.read_bytes() if path.is_file() else retrieve(url, expected_size)
            file_hash = hashlib.md5(content).hexdigest()
            if len(content) != expected_size or file_hash != expected_md5:
                raise ValueError(f"size/MD5 mismatch ({len(content)} / {file_hash})")
            header = next(csv.reader(io.StringIO(content.decode("utf-8-sig")), delimiter="\t"))
            fields = t["verified_header"].split(" | ")
            if header != fields and not (header[0] in ("", "index") and header[1:] == fields):
                raise ValueError(f"unexpected header {header}")
            if len(header) == len(fields) + 1:
                item["index_column_original"] = header[0]
            if not path.exists():
                atomic_bytes(path, content)
            item.update(status="PASS", md5=file_hash, sha256=hashlib.sha256(content).hexdigest(), actual_bytes=len(content), url=url)
            break
        except Exception as error:
            item["attempts"].append({"url": url, "error": str(error)})
            time.sleep(.6)
    item.setdefault("status", "HOLD")
    receipt["files"].append(item)
    print(filename, item["status"], flush=True)
    atomic_bytes(RECEIPT, json.dumps(receipt, ensure_ascii=False, indent=2).encode())
