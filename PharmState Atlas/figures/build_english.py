"""Build reader-facing CSVs from immutable source files, retaining all source rows and columns."""
import csv
import hashlib
import io
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
TARGET = HERE / "english"
CULTURES = {
    "GBM 一代 Matrigel PDE，有外源 EGF/FGF": "First-passage GBM explant in Matrigel with exogenous EGF/FGF",
    "GBM 悬浮 GBO，0 天 CAR-T 未处理对照": "Glioblastoma suspension organoid, day-zero control without CAR-T exposure",
    "结直肠癌肿瘤来源 PDO，扩增后分化培养四天": "Colorectal tumor PDO, four days of differentiation culture after expansion",
    "胰胆管混合来源 PDO（2 位胰腺导管腺癌〔PDAC〕、1 位胆管癌，逐 PDO 组织学待核）": "Pancreatic and biliary PDOs (two PDAC donors and one cholangiocarcinoma donor; line-specific histology unresolved)",
    "胰腺导管腺癌来源上皮 PDO": "PDAC-derived epithelial PDO",
    "胰腺腺癌相关 PDO，0110 为腺癌 NOS（8140/3）": "Pancreatic adenocarcinoma-associated PDO; model 0110 is adenocarcinoma NOS (8140/3)",
}


def translate(key, value):
    if key == "culture_model" and value in CULTURES:
        return CULTURES[value]
    if key == "count_source" and value.startswith("ODRP修正_20261104/"):
        # The English copy gives the path relative to the frozen repair-release root.
        return value.removeprefix("ODRP修正_20261104/")
    if re.search(r"[\u3400-\u9fff]", value):
        raise ValueError(f"Unmapped source text in {key}")
    return value


def build():
    TARGET.mkdir(exist_ok=True)
    manifest = {}
    for panel, spec in json.loads((HERE / "datasets.json").read_text(encoding="utf-8")).items():
        name = spec["original"]
        original = (HERE / "sources" / name).read_bytes()
        text = original.decode("utf-8-sig")
        rows = list(csv.DictReader(io.StringIO(text)))
        reader = original
        if re.search(r"[\u3400-\u9fff]", text):
            output = io.StringIO(newline="")
            writer = csv.DictWriter(output, fieldnames=list(rows[0]), lineterminator="\r\n")
            writer.writeheader()
            writer.writerows({k: translate(k, v) for k, v in r.items()} for r in rows)
            reader = output.getvalue().encode("utf-8")
        (TARGET / name).write_bytes(reader)
        manifest[panel] = {
            "filename": name, "rows": len(rows),
            "originalSha256": hashlib.sha256(original).hexdigest(),
            "englishSha256": hashlib.sha256(reader).hexdigest(),
        }
    (TARGET / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    build()
