"""Promote the verified Utrecht manuscript and its database figure to the user's active folder."""
import os
import shutil
from hashlib import sha256
import json
from pathlib import Path
import tempfile

TASK=Path(__file__).resolve().parents[1]
TARGET=TASK.parent.parent/"manuscript/utrecht_results_20261130"
AUDIT=TASK/"audit"
FIG=TASK/"figures"


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def install(source, dest):
    if dest.is_file() and digest(source)==digest(dest):
        return
    with tempfile.NamedTemporaryFile(dir=dest.parent,prefix=".pharmstate-",suffix=".tmp",delete=False) as handle:
        tmp=Path(handle.name)
    try:
        shutil.copyfile(source,tmp)
        os.replace(tmp,dest)
    finally:
        tmp.unlink(missing_ok=True)
    assert digest(source)==digest(dest)


def main():
    paper=json.loads((AUDIT/"document_pdf.json").read_text("utf-8"))
    capture=json.loads((FIG/"capture.json").read_text("utf-8"))
    assert len(capture["captures"])==2 and all(digest(FIG/c["file"])==c["sha256"] for c in capture["captures"])
    original=TARGET/"作者审定稿.docx"
    staged=AUDIT/"utrecht_revised.docx"
    staged_pdf=staged.with_suffix(".pdf")
    assert digest(staged)==paper["main_docx_sha256"] and digest(staged_pdf)==paper["word_pdf_sha256"]
    receipt=AUDIT/"last_installed.json"
    previous=json.loads(receipt.read_text("utf-8")) if receipt.exists() else {}
    assert digest(original) in (digest(AUDIT/"utrecht_before.docx"),digest(staged),previous.get("docx")), "Master changed during the edit."
    pdf=original.with_suffix(".pdf")
    backup=AUDIT/"utrecht_before.pdf"
    if not backup.exists():
        shutil.copy2(pdf,backup)
    assert digest(pdf) in (digest(backup),digest(staged_pdf),previous.get("pdf")), "Master PDF changed during the edit."
    supp=TARGET/"数据库图与补充材料"
    supp.mkdir(exist_ok=True)
    for name in ("Fig6_PharmState_Atlas.pdf","C_search_records.csv","D_culture_pairs.csv","A_search.png","B_pathway.png","capture.json"):
        install(FIG/name,supp/name)
    install(staged,original)
    install(staged_pdf,pdf)
    receipt.write_text(json.dumps({"docx":digest(original),"pdf":digest(pdf)},indent=2),encoding="utf-8")
    print(original,digest(original),paper["pages"],paper["figure6_page"])


if __name__=="__main__":
    main()
