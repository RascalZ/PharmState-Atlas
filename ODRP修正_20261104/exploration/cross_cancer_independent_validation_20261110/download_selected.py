from common import *
import urllib.request
def fetch(url,dest):
 dest=Path(dest);dest.parent.mkdir(parents=True,exist_ok=True)
 if dest.exists():return
 count=sum(p.stat().st_size for p in (R/'downloads').rglob('*') if p.is_file())
 if count>10*1024**3:raise RuntimeError('download budget reached')
 req=urllib.request.Request(url,headers={'User-Agent':'ODRP-public-expression-validation/1.0'})
 start=time.time();time.sleep(.45)
 with urllib.request.urlopen(req,timeout=60) as f:
  size=f.headers.get('Content-Length');print('DOWNLOAD',dest.name,'bytes',size,flush=True)
  if size and count+int(size)>10*1024**3:raise RuntimeError('download would exceed budget')
  with dest.with_suffix(dest.suffix+'.part').open('wb') as out:
   got=0
   while True:
    b=f.read(1048576)
    if not b:break
    out.write(b);got+=len(b)
    if count+got>10*1024**3:raise RuntimeError('download budget reached')
  if size:assert got==int(size),(got,size)
 dest.with_suffix(dest.suffix+'.part').replace(dest)
 with (R/'sources/request_log.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps({'utc':now(),'url':url,'file':str(dest.relative_to(R)),'bytes':dest.stat().st_size,'sha256':sha(dest),'seconds':time.time()-start})+'\n')
 print('SAVED',dest.name,dest.stat().st_size,flush=True)
if __name__=='__main__':
 import argparse
 pa=argparse.ArgumentParser();pa.add_argument('mode',choices=['metadata','counts']);args=pa.parse_args()
 if args.mode=='metadata':
  u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE185nnn/GSE185214/suppl/GSE185214_metadata.txt.gz';fetch(u,R/'downloads/GSE185214'/u.rsplit('/',1)[-1])
  for x in json.loads((R/'metadata/GSE296813_records.json').read_text()):
   if x['id'] not in ['GSM8977486','GSM8977488','GSM8977490','GSM8977492']:continue
   for k,vs in x.items():
    if k.startswith('!Sample_supplementary_file'):
     for u in vs:
      if 'matrix.mtx' not in u:fetch(u.replace('ftp://','https://'),R/'downloads/GSE296813'/u.rsplit('/',1)[-1])
 else:
  u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE185nnn/GSE185214/suppl/GSE185214_scRNAseq_counts.txt.gz';fetch(u,R/'downloads/GSE185214'/u.rsplit('/',1)[-1])
  for x in json.loads((R/'metadata/GSE297148_records.json').read_text()):
   if x['id'] not in ['GSM8984694','GSM8984696']:continue
   for k,vs in x.items():
    if k.startswith('!Sample_supplementary_file'):
     for u in vs:
      if u.endswith('.h5ad'):fetch(u.replace('ftp://','https://'),R/'downloads/GSE297148'/u.rsplit('/',1)[-1])
