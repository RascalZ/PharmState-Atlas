"""Check citations, preserved Utrecht results, figure embedding, data panels, and final PDF."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as X
import csv
import json
import re
import shutil
import subprocess
import unicodedata

TASK=Path(__file__).resolve().parents[1]
AUDIT=TASK/"audit"
FIG=TASK/"figures"
BASELINE=AUDIT/"utrecht_before.docx"
DOCX=AUDIT/"utrecht_revised.docx"
PDF=DOCX.with_suffix(".pdf")
NS={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main",
    "wp":"http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing",
    "a":"http://schemas.openxmlformats.org/drawingml/2006/main",
    "r":"http://schemas.openxmlformats.org/officeDocument/2006/relationships"}


def paragraphs(tree):
    return ["".join(t.text or "" for t in p.findall(".//w:t",NS)) for p in tree.findall("w:body/w:p",NS)]


def paper_text(path):
    raw=subprocess.check_output([shutil.which("pdftotext"),"-enc","UTF-8","-layout",str(path),"-"]).decode()
    return ["".join(unicodedata.normalize("NFKC",t).split()) for t in raw.split("\f") if t.strip()]


def main():
    with ZipFile(BASELINE) as base, ZipFile(DOCX) as doc:
        orig=paragraphs(X.fromstring(base.read("word/document.xml")))
        t=X.fromstring(doc.read("word/document.xml"))
        edited=paragraphs(t)
        position=-1
        for i,pp in enumerate(orig):
            if not pp:
                continue
            if i==0:
                pp=pp.replace("2026年11月24日","2026年11月30日")
            idx=next(i for i in range(position+1,len(edited)) if edited[i].startswith(pp))
            position=idx
        rels={e.get("Id"):e.get("Target") for e in X.fromstring(doc.read("word/_rels/document.xml.rels"))}
        images=t.findall(".//wp:inline",NS)
        assert len(images)==6
        ref=images[-1].find(".//a:blip",NS).get("{"+NS["r"]+"}embed")
        assert doc.read("word/"+rels[ref])==(FIG/"Fig6_PharmState_Atlas.png").read_bytes()
        assert all(base.read(n)==doc.read(n) for n in base.namelist() if n not in {"word/document.xml","word/_rels/document.xml.rels"})
        assert any("2025.1.Hs/h.all.v2025.1.Hs.symbols.gmt" in v for v in rels.values())
        assert any("30d986a3353bc8c9d7c57d25d820ef683f1656a9/data/SSc.RData" in v for v in rels.values())
    pages=paper_text(PDF)
    full="".join(pages)
    terms=["0.066","0.214","P18","P26","18次比较","−0.008","8,199","747","7/9","sig-20898","M5898",
           "2025.1.Hs","2.2.2","EGAS00001004661","S2b","39条LD50","−0.50","图6D","补图S16","pharmstate-tools-20261130"]
    for term in terms: assert term in full,term
    assert all(len(p)>65 for p in pages)
    figure_pages=[i for i,p in enumerate(pages,1) if "图6PharmStateAtlas" in p]
    assert len(figure_pages)==1
    assert "7株因分组共同支持不足" in pages[figure_pages[0]-1]
    with (FIG/"C_search_records.csv").open(encoding="utf-8-sig") as h: bars=list(csv.DictReader(h))
    with (FIG/"D_culture_pairs.csv").open(encoding="utf-8-sig") as h: dots=list(csv.DictReader(h))
    assert sum(int(a["records"]) for a in bars)==747 and len(dots)==5
    real=TASK.parent/"pharmstate_tools_20261130"/"case"/"auc_pairs.csv"
    with real.open(encoding="utf-8-sig") as h: pairs={x["unit"]:x for x in csv.DictReader(h) if x["effect"]}
    for dot in dots:
        actual=pairs[dot["culture"]]
        assert float(actual["effect"])==float(dot["dna_repair_contrast"])
        assert float(actual["auc"])==float(dot["proliferation_inhibition_auc"])
        assert int(actual["source_row"])==int(dot["measurement_row"])
    report={"pages":len(pages),"figure6_page":figure_pages[0],"main_figures":len(images),
        "original_Utrecht_paragraphs_verified_in_order":True,"original_parts_preserved":True,"visible_numeric_and_source_terms":terms,
        "figure_C_records":747,"figure_D_source_verified_pairs":len(dots),
        "main_docx_sha256":sha256(DOCX.read_bytes()).hexdigest(),"word_pdf_sha256":sha256(PDF.read_bytes()).hexdigest()}
    (AUDIT/"document_pdf.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
    print(report)


if __name__=="__main__":
    main()
