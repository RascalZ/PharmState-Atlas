"""Extract the two supplementary tables printed in the approved supplementary DOCX."""
import argparse
import csv
import io
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "PharmState-Research/manuscript/round2_spacing_20261127/补充结果与图注.docx"
OUTPUT = ROOT / "reproduce/supplementary"
WORD = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
TABLES = (
    ("补表S1 ", "S1_held_out_donors.csv", "供者", 18),
    ("补表S2 ", "S2_key_estimates.csv", "比较", 7),
)


def cell_text(element):
    return "".join(node.text or "" for node in element.findall(".//w:t", WORD))


def extract():
    with ZipFile(SOURCE) as archive:
        body = ElementTree.fromstring(archive.read("word/document.xml")).find("w:body", WORD)
    found = {}
    expected = None
    for block in body:
        if block.tag.endswith("}p"):
            caption = cell_text(block).strip()
            label = next((entry for entry in TABLES if caption.startswith(entry[0])), None)
            if label:
                expected = label
        elif block.tag.endswith("}tbl") and expected:
            _, filename, first_header, count = expected
            rows = [[cell_text(cell) for cell in row.findall("w:tc", WORD)] for row in block.findall("w:tr", WORD)]
            if rows[0][0] != first_header or len(rows) != count + 1 or filename in found:
                raise ValueError(f"Supplementary table structure changed: {filename}")
            stream = io.StringIO(newline="")
            csv.writer(stream, lineterminator="\n").writerows(rows)
            found[filename] = stream.getvalue().encode("utf-8-sig")
            expected = None
    if len(found) != len(TABLES):
        raise ValueError("Could not locate both numbered tables")
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Write the extracted CSVs to reproduce/supplementary")
    args = parser.parse_args()
    for filename, data in extract().items():
        path = OUTPUT / filename
        if args.write:
            OUTPUT.mkdir(exist_ok=True)
            path.write_bytes(data)
        elif path.read_bytes() != data:
            raise ValueError(f"CSV differs from the source document: {filename}")
        print(filename)


if __name__ == "__main__":
    main()
