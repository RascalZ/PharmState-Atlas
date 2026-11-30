"""Resume the two metadata-screened, author-released GSE313368 RNA objects."""
import argparse
import gzip
import subprocess
from common import *

GEO="https://ftp.ncbi.nlm.nih.gov/geo"
OBJECTS={
    "microwell":("GSM9367085_sunbio_3_donor_3_atlas.Robj.gz",
                "/samples/GSM9367nnn/GSM9367085/suppl/",347800926),
    "cultrex":("GSE313368_Cultrex_3Experiment_Merge.Robj.gz",
                "/series/GSE313nnn/GSE313368/suppl/",204627277),
    "injury":("GSE313368_Injury_Merge_Small.Robj.gz",
                "/series/GSE313nnn/GSE313368/suppl/",524896042)
}

def fetch(k):
    name,branch,total=OBJECTS[k]
    url=GEO+branch+name
    dest=IN/"reference"/name
    receipt=CHECK/("reference_"+k+"_download.json")
    if receipt.exists() and dest.exists():
        r=load(receipt)
        if r["status"]=="PASS" and r["source"]==url and r["bytes"]==total and sha(dest)==r["sha256"]:
            print("REFERENCE_REUSE",k,total)
            return
    stage=dest.with_name(dest.name+".part")
    retries=[]
    stalled=0
    for j in range(12):
        start=stage.stat().st_size if stage.exists() else 0
        if start>=total:
            break
        r=subprocess.run(["curl.exe","--silent","--show-error","--fail","--location","--connect-timeout","15",
             "--speed-limit","20000","--speed-time","160","--max-time","1200","--continue-at","-","--output",relative(stage),
             "--write-out","%{http_code} %{size_download}",url],cwd=TASK,text=True,capture_output=True)
        end=stage.stat().st_size if stage.exists() else 0
        note={"try":j+1,"start_bytes":start,"end_bytes":end,"code":r.returncode,"http":r.stdout.strip(),
              "detail":r.stderr.strip()[-500:]}
        retries.append(note)
        print("REFERENCE_TRANSFER",k,start,end,total,r.returncode,flush=True)
        stalled=stalled+1 if end<=start else 0
        if end==total or stalled>=4:
            break
    if stage.exists() and stage.stat().st_size==total:
        try:
            with gzip.open(stage,"rb") as f:
                assert f.read(2) in (b"RD",b"X\n")
                while f.read(8*2**20):
                    pass
            stage.replace(dest)
            save(receipt,{"status":"PASS","source":url,"time_beijing":now(),"bytes":total,
                 "sha256":sha(dest),"attempts":retries,"local":relative(dest),"gzip_full_stream_verified":True})
            return
        except (OSError,EOFError,AssertionError) as exc:
            retries.append({"integrity_error":str(exc)})
    save(receipt,{"status":"HOLD","source":url,"time_beijing":now(),"expected_bytes":total,"attempts":retries})
    raise RuntimeError("Reference acquisition did not qualify: "+k)

if __name__=="__main__":
    arg=argparse.ArgumentParser()
    arg.add_argument("candidate",choices=OBJECTS)
    fetch(arg.parse_args().candidate)
