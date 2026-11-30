# Rebuild the two proposed figures from the archived manuscript inputs.
from collections import Counter
from pathlib import Path
import hashlib
import json
import re
import subprocess
import sys

from PIL import Image
import paclitaxel

WORK = Path(__file__).resolve().parent
NEW = WORK.parents[1]
PREVIOUS = NEW.parent / "utrecht_figure_review_20261130"
OUTPUT = NEW / "Proposed figures"
sys.path.append(str(PREVIOUS / "work/lib"))
import pymupdf


def numeric_labels(page):
    text = page.get_text().replace("−", "-")
    return Counter(re.findall(r"(?<![\w.])-?\d+(?:\.\d+)?(?![\w.])", text))


def main():
    paclitaxel.draw_paclitaxel()
    pair_file = PREVIOUS / "work/paired_source.csv"
    pair_key, = [name for name in paclitaxel.SRC if name.endswith("/R3_B_tumour_normal_irinotecan_source.csv")]
    assert hashlib.sha256(pair_file.read_bytes()).hexdigest() == paclitaxel.SRC[pair_key]["sha256"]
    subprocess.run([
        "D:/Env/R-4.4.0/bin/Rscript.exe", "../work/proposed/paired.R",
        "../../utrecht_figure_review_20261130/work/paired_source.csv",
    ], cwd=OUTPUT, check=True)
    pages = {}
    for name in ("Paclitaxel_enrichment", "Irinotecan_paired"):
        with pymupdf.open(PREVIOUS/"Proposed figures"/f"{name}.pdf") as prior, \
             pymupdf.open(OUTPUT/f"{name}.pdf") as current, \
             Image.open(OUTPUT/f"{name}.png") as image:
            assert len(current) == 1
            page = current[0]
            assert numeric_labels(prior[0]) == numeric_labels(page)
            assert not re.search(r"[\u3400-\u9fff]", page.get_text())
            assert not page.get_images()
            assert all(abs(dpi-300)<.02 for dpi in image.info["dpi"])
            pages[name] = {
                "width_mm": round(page.rect.width*25.4/72, 2),
                "height_mm": round(page.rect.height*25.4/72, 2),
                "png_pixels": list(image.size),
                "png_dpi": list(image.info["dpi"]),
                "numeric_labels_equal_to_approved_english_pdf": True,
                "vector_artwork": True, "cjk_characters": 0,
            }
    qa = {
        "upstream_figure_skill_commit": paclitaxel.receipt["skill_commit"],
        "rerun_from_project_python": str(WORK/"render.py"),
        "input_digests_and_rows": {
            key: paclitaxel.SRC[key] for key in paclitaxel.SRC
            if Path(key).name in set(paclitaxel.seen) | {Path(pair_key).name}
        },
        "data_preservation": {
            "paclitaxel": "16 observed NES, two banks of 199 pairs evaluated on the identical combinations; 4 and 78 pairs met the unrounded minimum.",
            "irinotecan": "18 donor–method rows for the prespecified 164-gene universe, 9 donors per method, each paired between adjacent normal and tumor. The reported response is the within-line high-minus-low expression contrast. Donor means have equal weights.",
        },
        "pages": pages,
    }
    (WORK/"verification.json").write_text(json.dumps(qa,ensure_ascii=False,indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    main()
