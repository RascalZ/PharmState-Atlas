"""Retrieve only the four official Ctrl author count matrices, with resumable receipts."""
import re
import subprocess
from urllib.parse import urlparse

from common import *

DS = "GSE296813"
GEO = IND / "metadata" / (DS + "_records.json")
PDF = INPUT / "external_access/Danieli-Mackay_2026.pdf"
ROOT = INPUT / "gse296813_counts"
RECEIPT = CHECK / "gse296813_download.json"
SUFFIXES = {"matrix": "matrix.mtx.gz", "features": "features.tsv.gz", "barcodes": "barcodes.tsv.gz"}


def sample_listing(plan):
    records = jread(GEO)
    candidates = jread(HANDOFF / "GSE296813_特征轴预查.json")
    assert {r["GSM"] for r in candidates} == set(plan["GSE296813_roster"])
    assert len([r for r in records if r["entity"] == "^SAMPLE"]) == 9
    source = {r["id"]: r for r in records if r["entity"] == "^SAMPLE"}
    result = []
    for e in candidates:
        gsm, model = e["GSM"], e["model"]
        assert re.fullmatch(r"GSM\d{7}",gsm) and re.fullmatch(r"PDO\d+T",model)
        sample = source[gsm]
        assert sample["!Sample_title"] == ["scRNA_"+model]
        assert sample["!Sample_taxid_ch1"] == ["9606"]
        assert "cell line: "+model in sample["!Sample_characteristics_ch1"]
        assert "cell type: Patient derived organoids" in sample["!Sample_characteristics_ch1"]
        assert any("cell_ranger/3.1.0 counts function" in v for v in sample["!Sample_data_processing"])
        stem = gsm+"_Pan"+model[3:]+"_Ctrl."
        urls = [url for k, arr in sample.items() if k.startswith("!Sample_supplementary_file") for url in arr]
        found = {}
        for url in urls:
            u = urlparse(url)
            assert u.scheme in ("ftp","https") and u.netloc == "ftp.ncbi.nlm.nih.gov"
            assert u.path.startswith(f"/geo/samples/GSM8977nnn/{gsm}/suppl/{stem}")
            name = u.path.rsplit("/",1)[-1]
            k, = [k for k,s in SUFFIXES.items() if name==stem+s]
            found[k] = {"name":name,"url":u._replace(scheme="https").geturl()}
        assert len(urls) == len(found) == 3
        result.append(e | {"inputs":found})
    return result


def main():
    plan = validate_freeze()["r4"]
    assert jread(CHECK / "r4_baseline_qa.json")["status"]=="PASS"
    assert PDF.is_file() and PDF.stat().st_size==11906602
    assert (TASK / "GSE296813_资格核查.md").is_file()
    ROOT.mkdir(exist_ok=True,parents=True)
    status = jread(RECEIPT) if RECEIPT.exists() else {"study":DS,"attempts":{}}
    status["publication"] = {
        "url":"https://hdl.handle.net/21.11116/0000-0013-9CB3-1","doi":"10.1016/j.celrep.2026.117649",
        "publisher_version_sha256":sha(PDF), "pages":"6 (4 PDOs); 21–23 (culture and controls)"}
    status["records_sha256"] = sha(GEO)
    for cand in sample_listing(plan):
        matrix = cand["inputs"]["matrix"]
        dest = ROOT / matrix["name"]
        old = status["attempts"].get(cand["GSM"], {})
        if old.get("status")=="PASS" and dest.is_file() and sha(dest)==old["sha256"]:
            print("REUSE_DOWNLOAD", cand["GSM"], flush=True)
            continue
        part = dest.with_suffix(".gz.part")
        response = subprocess.run(["curl.exe","--ssl-revoke-best-effort","--silent","--show-error",
            "--fail","--location","--connect-timeout","15","--max-time","180","--max-filesize","180000000",
            "--output",str(part),"--write-out","%{http_code}",matrix["url"]],
            capture_output=True,text=True,encoding="utf-8",errors="replace")
        outcome = {"time_beijing":now(),"url":matrix["url"],"http_status":response.stdout,
                   "exit_code":response.returncode}
        if response.returncode==0 and response.stdout=="200" and part.stat().st_size>1024:
            with part.open("rb") as f:
                assert f.read(2)==b"\x1f\x8b"
            part.replace(dest)
            outcome |= {"status":"PASS","bytes":dest.stat().st_size,"sha256":sha(dest),"path":loc(dest)}
        else:
            outcome |= {"status":"HOLD","reason":"public_matrix_retrieval_failed"}
        status["attempts"][cand["GSM"]] = outcome
        jwrite(RECEIPT,status)
        print("GSE296813_DL",cand["GSM"],outcome["status"],outcome["http_status"],flush=True)


if __name__ == "__main__":
    main()
