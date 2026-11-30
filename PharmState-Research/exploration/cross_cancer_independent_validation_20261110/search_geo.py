from common import *
import urllib.request,urllib.parse
queries={
 'pdac_sc':'(pancreatic OR pancreas OR PDAC) AND (organoid OR organoids) AND ("single cell" OR "single-cell" OR "scRNA-seq" OR "single nucleus") AND "Homo sapiens"[Organism] AND gse[ETYP]',
 'gbm_sc':'(glioblastoma OR glioma) AND (organoid OR organoids OR explant) AND ("single cell" OR "single-cell" OR "scRNA-seq" OR "single nucleus") AND "Homo sapiens"[Organism] AND gse[ETYP]'
}
def fetch(endpoint,params,name):
 path=R/'sources'/name
 if path.exists():return json.loads(path.read_text())
 time.sleep(.45);url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+endpoint+'?'+urllib.parse.urlencode(params)
 req=urllib.request.Request(url,headers={'User-Agent':'ODRP-public-metadata-review/1.0','Accept':'application/json'})
 with urllib.request.urlopen(req,timeout=60) as response:b=response.read()
 data=json.loads(b);path.write_bytes(b)
 with (R/'sources/request_log.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps({'utc':now(),'url':url,'file':str(path.relative_to(R)),'bytes':len(b),'sha256':sha(path)},ensure_ascii=False)+'\n')
 return data
allrows=[]
for key,q in queries.items():
 a=fetch('esearch.fcgi',{'db':'gds','term':q,'retmode':'json','retmax':200},key+'_search.json')['esearchresult'];n=int(a['count']);ids=a['idlist'];assert n==len(ids) and n<=200,(key,n,len(ids))
 if ids:
  for j in range(0,len(ids),50):
   b=fetch('esummary.fcgi',{'db':'gds','id':','.join(ids[j:j+50]),'retmode':'json'},f'{key}_summary_{j}.json')['result']
   for uid in b['uids']:
    z=b[uid];allrows.append({'query':key,'uid':uid,'accession':z['accession'],'title':z.get('title'),'summary':z.get('summary'),'n_samples':z.get('n_samples'),'taxon':z.get('taxon'),'gdstype':z.get('gdstype'),'pubmedids':';'.join(map(str,z.get('pubmedids',[]))),'pdat':z.get('pdat'),'full_record_json':json.dumps(z,ensure_ascii=False)})
 print(key,'count',n,flush=True)
pd.DataFrame(allrows).to_csv(R/'metadata/GEO_search_candidates.csv',index=False,encoding='utf-8-sig');print(pd.DataFrame(allrows)[['query','accession','title','n_samples']].to_string(index=False))
