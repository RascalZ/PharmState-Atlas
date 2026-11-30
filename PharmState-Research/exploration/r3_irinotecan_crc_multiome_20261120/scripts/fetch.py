"""Retrieve the public inputs with resilient, size-checked HTTP and local receipts."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import subprocess
import time
from common import *

UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/"
REFS = {
 "hg38.2bit":(UCSC+"hg38.2bit",835393456),
 "hg38.chrom.sizes":(UCSC+"hg38.chrom.sizes",None),
 "UCSC_hg38_md5sum.txt":(UCSC+"md5sum.txt",None),
 "blacklist_hg38_unified.rda":("https://raw.githubusercontent.com/stuart-lab/signac/1.14.0/data/blacklist_hg38_unified.rda",9954),
 "gencode.v44.annotation.gtf.gz":("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz",None),
 "Yu_2025_supplement.pdf":("https://pmc-oa-opendata.s3.amazonaws.com/PMC12541563.1/IJC-157-2619-s001.pdf",None),
 "Yu_06_single_rds_snATAC.r":("https://raw.githubusercontent.com/zhijunyuu/CRC/185b35adee82c3582cef1b6246aeaf9c79637ff3/scripts/06_single_rds_snATAC.r",None),
 "MA0024.3_JASPAR.json":("https://jaspar.elixir.no/api/v1/matrix/MA0024.3/",None),
}


def header_is_valid(p,name):
    with p.open("rb") as f:
        start = f.read(8)
    if name.endswith(".gz"):
        return start[:2]==b"\x1f\x8b"
    if name.endswith(".h5"):
        return start==b"\x89HDF\r\n\x1a\n"
    if name.endswith(".2bit"):
        return start[:4] in (bytes.fromhex("1a412743"),bytes.fromhex("4327411a"))
    if name.endswith(".pdf"):
        return start.startswith(b"%PDF")
    return bool(start)


def fetch_one(name,url,expected):
    assert Path(name).name==name
    out = PUBLIC/name
    part = PUBLIC/(name+".part")
    receipt = download_receipt(name)
    if receipt.exists() and out.is_file():
        rec = load(receipt)
        if rec["status"]=="PASS" and rec["url"]==url and rec["bytes"]==out.stat().st_size and sha(out)==rec["sha256"]:
            return name,"CACHED",rec["bytes"]
    tries = []
    misses = 0
    for _ in range(40 if expected and expected>=100*2**20 else 6):
        n = part.stat().st_size if part.is_file() else 0
        if expected is not None and n>expected:
            tries.append({"reason":"partial exceeds expected size"})
            break
        if not (expected is not None and n==expected and header_is_valid(part,name)):
            # Unknown-length metadata can be retrieved again from the start.
            args = ["--continue-at","-"] if expected is not None and n else []
            cmd = ["curl.exe","--silent","--show-error","--fail","--location","--ssl-revoke-best-effort",
                   "--max-redirs","4","--connect-timeout","25","--speed-limit","10000","--speed-time","480",
                   "--max-time","14400","--write-out","%{http_code} %{size_download}","--output",str(part),*args,url]
            result = subprocess.run(cmd,capture_output=True,text=True,encoding="utf-8",errors="replace")
            tries.append({"date":now(),"start_bytes":n,"exit":result.returncode,
                         "server_result":result.stdout.strip(),"error":result.stderr.strip()[:600]})
            if result.returncode:
                after = part.stat().st_size if part.is_file() else 0
                tries[-1]["bytes_held_after_attempt"] = after
                misses = 0 if after>n else misses+1
                print("PUBLIC_RETRY",name,result.returncode,f"{after}/{expected}",flush=True)
                if misses>=5:
                    break
                if misses:
                    time.sleep(2**misses)
                continue
        size = part.stat().st_size
        if (expected is None or expected==size) and header_is_valid(part,name):
            part.replace(out)
            save(receipt,{"status":"PASS","time_beijing":now(),"url":url,
                         "bytes":size,"expected_bytes":expected,"sha256":sha(out),"attempts":tries})
            return name,"PASS",size
    save(receipt,{"status":"HOLD","time_beijing":now(),"url":url,"expected_bytes":expected,"attempts":tries,
                  "reason":"public HTTP or file size/magic check did not complete; inspect receipt and resume"})
    return name,"HOLD",0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("scope",choices=("normal","fragments","refs"))
    ap.add_argument("--donor",action="append")
    ap.add_argument("--workers",type=int,default=2)
    ap.add_argument("--skip-genome",action="store_true")
    a = ap.parse_args()
    frozen()
    PUBLIC.mkdir(parents=True,exist_ok=True)
    if a.scope=="refs":
        req = [[k,*v] for k,v in REFS.items() if not (a.skip_genome and k=="hg38.2bit")]
    else:
        manifest = ordered_roster()
        if a.donor:
            manifest = manifest[manifest.donor.isin(a.donor)]
            assert len(manifest)==len(set(a.donor))
        names = ("normal_h5_file","normal_h5","normal_h5_bytes") if a.scope=="normal" else (
            "tumor_fragment_file","tumor_fragments","tumor_fragment_bytes")
        req = list(manifest[list(names)].itertuples(index=False,name=None))
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        proc = [pool.submit(fetch_one,*q) for q in req]
        for f in as_completed(proc):
            print("PUBLIC_FILE",a.scope,*f.result(),flush=True)


if __name__=="__main__":
    main()
