"""Assign the publication numbers using the exact two approved native renderers."""
from pathlib import Path
from collections import Counter
import hashlib
import json
import os
import subprocess
import sys

import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
MAN = HERE.parents[2]
PREVIOUS = MAN / "utrecht_figures_rawsci_palette_20261130"
ARCHIVE = MAN / "utrecht_figure_review_20261130"
SRC = PREVIOUS / "work/proposed"
sys.path.append(str(ARCHIVE / "work/lib"))
import pymupdf

OLD_TITLE = "Proposed supplementary figure"
FIGURES = {"Paclitaxel_enrichment":17, "Irinotecan_paired":18}


def checked_replace(code, old, new):
    assert code.count(old) == 1, old
    return code.replace(old, new)


def render():
    source = SRC / "paclitaxel.py"
    code = checked_replace(source.read_text("utf8"), OLD_TITLE, "Supplementary Figure S17")
    code = checked_replace(code, "OUT = WORK.parents[1]/'Proposed figures'", "OUT = DEST")
    code = checked_replace(code, "save(f,'Paclitaxel_enrichment')", "save(f,'Figure_S17')")
    exec(compile(code, str(source), "exec"), {"__name__":"__main__", "__file__":str(source), "DEST":HERE})
    source = SRC / "paired.R"
    code = checked_replace(source.read_text("utf8"), OLD_TITLE, "Supplementary Figure S18")
    for ext in ("pdf","png"):
        code = checked_replace(code,"Irinotecan_paired."+ext,"Figure_S18."+ext)
    # R uses the system code page for its command-line file names.
    # Both inputs to R are expressed relative to its explicit working directory.
    (HERE / "render_s18.R").write_text(code, "utf8")
    csv = ARCHIVE / "work/paired_source.csv"
    subprocess.run(["D:/Env/R-4.4.0/bin/Rscript.exe", "render_s18.R", os.path.relpath(csv,HERE)], cwd=HERE, check=True)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(name, number):
    old = PREVIOUS / "Proposed figures" / name
    new = HERE / f"Figure_S{number}"
    new_title = f"Supplementary Figure S{number}"
    result = {}
    for ext in (".pdf",".png"):
        result[ext] = {kind:digest(p.with_suffix(ext)) for kind,p in [("approved_sha256",old),("final_sha256",new)]}
    with pymupdf.open(old.with_suffix(".pdf")) as before, pymupdf.open(new.with_suffix(".pdf")) as after:
        assert len(before)==len(after)==1
        a,b = before[0],after[0]
        assert a.rect == b.rect
        assert OLD_TITLE in a.get_text() and "proposed" not in b.get_text().lower()
        assert a.get_text().replace(OLD_TITLE,new_title) == b.get_text()
        assert a.get_drawings() == b.get_drawings()
        assert not a.get_images() and not b.get_images()
        title_rect = (a.search_for(OLD_TITLE)+b.search_for(new_title))
        assert len(title_rect)==2
        margin = pymupdf.Rect(title_rect[0]) | title_rect[1]
        # Confirm the entire rest of each page is pixel-identical at 300 dpi.
        a_rgb = np.asarray(a.get_pixmap(dpi=300).pil_image())
        b_rgb = np.asarray(b.get_pixmap(dpi=300).pil_image())
        indices = np.argwhere(np.any(a_rgb != b_rgb,axis=2))
        assert len(indices)>0
        y0,x0 = indices.min(axis=0); y1,x1 = indices.max(axis=0)
        diff_rect = pymupdf.Rect(x0*72/300,y0*72/300,(x1+1)*72/300,(y1+1)*72/300)
        assert (margin + (-1,-1,1,1)).contains(diff_rect), (diff_rect,margin)
        result["pdf_pixels_changed_within_header_bbox_pt"] = list(diff_rect)
        result["vector_path_count"] = len(b.get_drawings())
        result["PDF_text_equal_except_title"] = True
        result["page_size_pt"] = list(b.rect)[2:]
    with Image.open(old.with_suffix(".png")) as a, Image.open(new.with_suffix(".png")) as b:
        assert a.size==b.size and a.info["dpi"]==b.info["dpi"]
        a_rgb,b_rgb=np.asarray(a.convert("RGB")),np.asarray(b.convert("RGB"))
        yy,xx = np.where(np.any(a_rgb!=b_rgb,axis=2))
        scale = 300/72
        assert min(yy)>(margin.y0-4)*scale and max(yy)<(margin.y1+4)*scale
        assert min(xx)>(margin.x0-4)*scale and max(xx)<(margin.x1+4)*scale
        result["PNG_pixels_changed_within_header_bbox_px"] = list(map(int,[min(xx),min(yy),max(xx)+1,max(yy)+1]))
        result["PNG_dimensions"] = a.size
        result["PNG_dpi"] = a.info["dpi"]
    return result


if __name__ == "__main__":
    render()
    checks = {f"Figure S{n}":verify(k,n) for k,n in FIGURES.items()}
    (HERE/"verification.json").write_text(json.dumps(checks,indent=2),encoding="utf8")
    print(json.dumps(checks,indent=2))

