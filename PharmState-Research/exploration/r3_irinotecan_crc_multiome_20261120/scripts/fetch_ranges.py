"""Resume exact ranges of a small set of already indexed public large files."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import re
import shutil
import subprocess
import time
from common import *
from fetch import REFS,header_is_valid

CHUNK = 32*2**20


def full_response(partial,header,start,end,total):
    if not (header.is_file() and partial.is_file() and partial.stat().st_size==end-start+1):
        return False
    h = header.read_text(encoding="ascii",errors="replace")
    rg = re.findall(r"(?im)^content-range:[ \t]*bytes[ \t]+([0-9]+)-([0-9]+)/([0-9]+)[ \t]*$",h)
    return bool(rg and tuple(map(int,rg[-1]))==(start,end,total) and re.search(r"HTTP/[^ ]+ 206",h))


def single_range(job):
    url,start,end,total,target = job
    proof = target.with_suffix(".json")
    if target.is_file() and proof.is_file():
        old = load(proof)
        if (old["url"]==url and old["start"]==start and old["end"]==end and old["total"]==total and
                target.stat().st_size==end-start+1 and sha(target)==old["sha256"]):
            return target
    partial = target.with_suffix(".part")
    header = target.with_suffix(".headers")
    checks = []
    for attempt in range(4):
        if full_response(partial,header,start,end,total):
            break
        call = ["curl.exe","--silent","--show-error","--fail","--location","--max-redirs","4",
                "--ssl-revoke-best-effort","--connect-timeout","25","--max-time","255",
                "--max-filesize",str(CHUNK+1024),"--range",f"{start}-{end}","--dump-header",str(header),
                "--output",str(partial),"--write-out","%{http_code} %{size_download}",url]
        c = subprocess.run(call,capture_output=True,text=True,encoding="utf-8",errors="replace")
        checks.append({"try":attempt+1,"exit":c.returncode,"http":c.stdout.strip()})
        if c.returncode==0 and c.stdout.startswith("206 ") and full_response(partial,header,start,end,total):
            break
        if attempt<3:
            time.sleep(2**(attempt+1))
    else:
        raise RuntimeError(f"HTTP range incomplete at {start}-{end}: {checks}")
    partial.replace(target)
    save(proof,{"url":url,"start":start,"end":end,"total":total,"sha256":sha(target),"attempts":checks})
    header.unlink(missing_ok=True)
    return target


def confirm_prefix(name,url,total,shard):
    path = PUBLIC/(name+".part")
    if not path.is_file() or not header_is_valid(path,name):
        raise RuntimeError("no retained whole-transfer prefix with the indexed file magic")
    n = path.stat().st_size
    if not 131072<=n<total:
        raise RuntimeError("whole-transfer prefix is too small or complete")
    probes = []
    for start in (0,n-65536):
        out = shard/f"prefix_probe_{start}.bin"
        single_range((url,start,start+65535,total,out))
        with path.open("rb") as stream:
            stream.seek(start)
            assert stream.read(65536)==out.read_bytes()
        probes.append({"offset":start,"length":65536,"sha256":sha(out)})
    check = {"name":name,"source":url,"expected_total":total,"retained_prefix_bytes":n,
             "retained_prefix_sha256":sha(path),"proof":probes}
    assert path.stat().st_size==n
    save(shard/"verified_whole_prefix.json",check)
    return path,n,check


def get(name,url,total,workers,use_prefix=False):
    out = PUBLIC/name
    receipt = download_receipt(name)
    if receipt.exists() and out.exists():
        r = load(receipt)
        if r["status"]=="PASS" and r["url"]==url and r["bytes"]==total==out.stat().st_size and sha(out)==r["sha256"]:
            print("RANGE_CACHED",name,total,flush=True)
            return
    shard = PUBLIC/"ranges"/name
    shard.mkdir(parents=True,exist_ok=True)
    start = 0
    prefix = None
    if use_prefix:
        local = PUBLIC/(name+".part")
        if local.exists() and 131072<=local.stat().st_size<total:
            prefix,start,evidence = confirm_prefix(name,url,total,shard)
            shard = shard/f"suffix_from_{start}"
            shard.mkdir(exist_ok=True)
    jobs = [(url,k,min(total-1,k+CHUNK-1),total,shard/f"{i:04d}.bin")
            for i,k in enumerate(range(start,total,CHUNK))]
    failed = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(single_range,t):t for t in jobs}
        for i,future in enumerate(as_completed(pending),1):
            try:
                future.result()
            except (RuntimeError,OSError,ValueError) as exc:
                failed.append({"start":pending[future][1],"end":pending[future][2],"reason":str(exc)})
            if i%12==0 or i==len(jobs):
                print("RANGE_PROGRESS",name,i,len(jobs),"failures",len(failed),flush=True)
    if failed:
        save(receipt,{"status":"HOLD","url":url,"bytes_expected":total,"time_beijing":now(),
                     "reason":"Exact range checks failed; validated blocks are retained for resume","failures":failed})
        print("RANGE_HOLD",name,len(failed),flush=True)
        return
    tmp = PUBLIC/(name+".assembling")
    with tmp.open("wb") as dest:
        if prefix is not None:
            assert prefix.stat().st_size==start and sha(prefix)==evidence["retained_prefix_sha256"]
            with prefix.open("rb") as source:
                shutil.copyfileobj(source,dest,length=4*2**20)
        for _,_,_,_,target in jobs:
            with target.open("rb") as source:
                shutil.copyfileobj(source,dest,length=4*2**20)
    assert tmp.stat().st_size==total and header_is_valid(tmp,name)
    tmp.replace(out)
    save(receipt,{"status":"PASS","time_beijing":now(),"url":url,"bytes":total,
                  "expected_bytes":total,"sha256":sha(out),
                  "transport":"verified retained prefix plus HTTP 206 suffix" if prefix is not None else "validated HTTP 206 ranges",
                  "retained_prefix_evidence":evidence if prefix is not None else None,
                  "range_count":len(jobs),"range_size":CHUNK,"range_receipts":loc(shard)})
    for _,_,_,_,target in jobs:
        assert target.parent==shard
        target.unlink(missing_ok=True)
    print("RANGE_PASS",name,total,flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("scope",choices=("genome","fragments","normal"))
    ap.add_argument("--donor",action="append")
    ap.add_argument("--workers",type=int,default=5)
    ap.add_argument("--resume-whole-prefix",action="store_true",
                    help="stop the whole transfer first; verify both boundaries of its retained prefix at the same source")
    a = ap.parse_args()
    frozen()
    if a.scope=="genome":
        get("hg38.2bit",*REFS["hg38.2bit"],a.workers,a.resume_whole_prefix)
    else:
        x = ordered_roster()
        if a.donor:
            x = x[x.donor.isin(a.donor)]
            assert len(x)==len(set(a.donor))
        fields = ("normal_h5_file","normal_h5","normal_h5_bytes") if a.scope=="normal" else (
            "tumor_fragment_file","tumor_fragments","tumor_fragment_bytes")
        for u in x.itertuples(index=False):
            get(*(getattr(u,key) for key in fields),a.workers,a.resume_whole_prefix)


if __name__=="__main__":
    main()
