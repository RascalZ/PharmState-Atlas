"""Restore the hashed 60-row evidence CSV from the authors' original Table S2 workbook."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "PharmState Atlas"
UTRECHT = ROOT / "PharmState-Research/exploration/utrecht_irinotecan_bulk_pilot_20261124"
WORKBOOK_URLS = (
    "https://www.ebi.ac.uk/biostudies/files/S-EPMC6428276/NIHMS82103-supplement-Supp_Table_S2.xlsx",
    "https://ars.els-cdn.com/content/image/1-s2.0-S0092867415003736-mmc3.xlsx",
)
SOURCE_HASH = json.loads((UTRECHT / "protocol.json").read_bytes())["inputs"]["drug_book"]["sha256"]
EXPECTED = json.loads((SITE / "evidence/manifest.json").read_bytes())["sources"]["utrecht-response"]


def checked_workbook(content):
    if hashlib.sha256(content).hexdigest() != SOURCE_HASH:
        raise ValueError("Table S2 workbook differs from the registered SHA-256")
    return content


def download():
    errors = []
    for url in WORKBOOK_URLS:
        try:
            with urlopen(Request(url, headers={"User-Agent": "PharmState-Atlas/1.0"}), timeout=25) as response:
                return checked_workbook(response.read())
        except (OSError, ValueError) as exc:
            errors.append(str(exc))
    raise SystemExit("Could not retrieve the pinned Table S2. Supply it with --workbook. " + " / ".join(errors))


def extract(content):
    with (UTRECHT / "tables/s2b_keys_60.csv").open(encoding="utf-8-sig", newline="") as fh:
        keys = {int(row["source_row"]): row for row in csv.DictReader(fh)}
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("pdo","donor","gsm","s2b_row","drug_id","published_AUC","days","max_uM","lower_nominal_uM"))
    seen = set()
    wb = load_workbook(io.BytesIO(content), read_only=True, data_only=True)
    try:
        for line, row in enumerate(wb["Supplemental Table S2b"].iter_rows(max_col=7, values_only=True), 1):
            if row[1] != 1088:
                continue
            key = keys[line]
            if (key["pdo"], "Irinotecan", 5) != (row[0],row[2],row[3]):
                raise ValueError(f"Unexpected drug, dose or culture at S2b row {line}")
            writer.writerow((key["pdo"], key["donor"], key["gsm"], line, 1088, float(row[6]), 6, 5, 5/256))
            seen.add(line)
    finally:
        wb.close()
    result = stream.getvalue().encode("utf-8-sig")
    if seen != set(keys) or len(seen) != EXPECTED["row_count"] or hashlib.sha256(result).hexdigest() != EXPECTED["sha256"]:
        raise ValueError("The reconstructed CSV differs from the paper's frozen evidence table")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--workbook", type=Path, help="Local copy of Supplemental Table S2")
    inputs.add_argument("--download", action="store_true", help="Read the original workbook from its public archive")
    args = parser.parse_args()
    content = checked_workbook(args.workbook.read_bytes()) if args.workbook else download()
    data = extract(content)
    targets = (SITE / "evidence/sources" / EXPECTED["filename"], UTRECHT / "tables" / EXPECTED["filename"])
    for target in targets:
        if target.exists() and target.read_bytes() != data:
            raise SystemExit(f"Existing file differs; inspect before replacing: {target}")
    for target in targets:
        if not target.exists():
            with TemporaryDirectory(dir=target.parent) as folder:
                pending = Path(folder) / target.name
                pending.write_bytes(data)
                pending.replace(target)
    print(f"Verified 60 repeat measurements across 19 cultures from 18 donors. SHA-256 {EXPECTED['sha256']}")


if __name__ == "__main__":
    main()
