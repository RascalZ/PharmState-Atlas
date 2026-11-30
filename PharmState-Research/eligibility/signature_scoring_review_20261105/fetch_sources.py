from pathlib import Path
import urllib.request, hashlib, json, datetime, time

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'sources'
COMMIT='30d986a3353bc8c9d7c57d25d820ef683f1656a9'
FILES=['data/SSc.RData','data/drugInfo.RData','R/Genesets.R','R/objects.R','tutorial/BCS_normalization/README.md','man/SSc.Rd','man/drugInfo.Rd']
log=[]
for file in FILES:
    url=f'https://raw.githubusercontent.com/cnio-bu/beyondcell/{COMMIT}/{file}'
    dest=OUT/('beyondcell_'+file.replace('/','_'))
    row={'url':url,'commit':COMMIT,'retrieved_at_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'path':str(dest)}
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'ODRP-signature-feasibility/1.0'})
        with urllib.request.urlopen(req,timeout=40) as resp:
            content=resp.read(20_000_001)
            if len(content)>20_000_000: raise ValueError('Exceeded bounded download size')
            row['http_status']=resp.status
        dest.write_bytes(content)
        row.update(bytes=len(content),sha256=hashlib.sha256(content).hexdigest(),status='retrieved')
    except Exception as exc: row.update(status='failed',error=str(exc))
    log.append(row)
    (ROOT/'retrieval_log.json').write_text(json.dumps(log,ensure_ascii=False,indent=2),encoding='utf-8')
    print(file,row['status'],row.get('bytes'),flush=True)
    time.sleep(.2)
