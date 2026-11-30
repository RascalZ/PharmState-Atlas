"""Retrieve only the nine official tumour-organoid matrices, with per-file receipts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import re
import subprocess

from context import *

RAW = PUBLIC/"matrices"
LOG = CHECK/"download_receipts"
SOFT = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294559/soft/GSE294559_family.soft.gz"
ARTICLE = ("https://pure.umcutrecht.nl/ws/portalfiles/portal/665643225/"
           "Intl_Journal_of_Cancer_-_2025_-_Yu_-_Single_cell_multi_omics_characterize_colorectal_tumors_adjacent_healthy_tissue_and.pdf")
GIT_TREE = "https://api.github.com/repos/zhijunyuu/CRC/git/trees/185b35adee82c3582cef1b6246aeaf9c79637ff3?recursive=1"
BASE_CURL = ["curl.exe","--silent","--show-error","--ssl-revoke-best-effort","--location",
             "--fail","--connect-timeout","15","--max-redirs","3"]


def fetch_small(url, name, signature):
    dest = PUBLIC/name
    if dest.exists():
        with dest.open("rb") as stream:
            assert stream.read(len(signature))==signature
        return dest
    temp = dest.with_suffix(dest.suffix+".part")
    subprocess.run([*BASE_CURL,"--max-time","45","--max-filesize","50000000",
                    "--output",str(temp),url],check=True)
    with temp.open("rb") as stream:
        assert stream.read(len(signature))==signature
    temp.replace(dest)
    return dest


def fetch_item(row):
    assert re.fullmatch(r"GSE294559_TO00[1-9]\.h5",row.candidate_filename)
    assert row.candidate_url_only==INDEX+row.candidate_filename
    dest = RAW/row.candidate_filename
    receipt = LOG/(dest.stem+".json")
    if receipt.exists() and dest.exists():
        previous = load(receipt)
        if previous["status"]=="PASS" and previous["sha256"]==sha(dest):
            return previous
    res = subprocess.run([*BASE_CURL,"--head","--max-time","30",row.candidate_url_only],
                         capture_output=True,text=True,encoding="utf-8",errors="replace")
    sizes = re.findall(r"(?im)^content-length:\s*(\d+)\s*$",res.stdout)
    expected = int(sizes[-1]) if sizes and res.returncode==0 else None
    if expected and not (0<expected<600000000):
        raise ValueError(f"Unexpected declared file size: {expected}")
    temp = dest.with_suffix(".h5.part")
    attempts = []
    for _ in range(2):
        resume = ["--continue-at","-"] if temp.is_file() and 0<temp.stat().st_size else []
        if not (expected and temp.exists() and temp.stat().st_size==expected):
            r = subprocess.run([*BASE_CURL,"--max-time","540","--max-filesize","600000000",*resume,
                                "--write-out","%{http_code}","--output",str(temp),row.candidate_url_only],
                               capture_output=True,text=True,encoding="utf-8",errors="replace")
            attempts.append({"http":r.stdout,"exit":r.returncode,"resume":bool(resume)})
            if r.returncode!=0:
                continue
        if temp.is_file() and (expected is None or temp.stat().st_size==expected):
            with temp.open("rb") as stream:
                assert stream.read(8)==b"\x89HDF\r\n\x1a\n"
            temp.replace(dest)
            report = {"status":"PASS","url":row.candidate_url_only,"candidate_filename":dest.name,
                      "location":loc(dest),"date_beijing":now(),"sha256":sha(dest),
                      "bytes":dest.stat().st_size,"expected_bytes":expected,"attempts":attempts}
            save(receipt,report)
            return report
    report = {"status":"HOLD","candidate_filename":dest.name,"url":row.candidate_url_only,
              "date_beijing":now(),"expected_bytes":expected,"attempts":attempts,
              "reason":"Public H5 retrieval or length verification incomplete"}
    save(receipt,report)
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("scope",choices=["metadata","matrices"])
    args = ap.parse_args()
    frozen()
    PUBLIC.mkdir(exist_ok=True,parents=True)
    if args.scope=="metadata":
        inputs = [fetch_small(SOFT,"GSE294559_family.soft.gz",b"\x1f\x8b"),
                  fetch_small(ARTICLE,"Yu_2025_author_article.pdf",b"%PDF"),
                  fetch_small(GIT_TREE,"author_github_tree.json",b"{")]
        assert load(inputs[-1])["sha"]=="185b35adee82c3582cef1b6246aeaf9c79637ff3"
        save(CHECK/"public_metadata_receipt.json",{"time_beijing":now(),"URLs":[SOFT,ARTICLE,GIT_TREE],
                                                   "files":attestation(inputs)})
    else:
        RAW.mkdir(exist_ok=True,parents=True)
        roster = read(INPUT/"candidate_roster.csv")
        with ThreadPoolExecutor(max_workers=2) as pool:
            for z in pool.map(fetch_item,roster.itertuples(index=False)):
                print("MATRIX_DOWNLOAD",z["candidate_filename"],z["status"],z.get("bytes"),flush=True)


if __name__=="__main__":
    main()
