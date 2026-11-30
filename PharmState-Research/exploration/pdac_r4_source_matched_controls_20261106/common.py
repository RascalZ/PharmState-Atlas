from pathlib import Path
import sys,json,hashlib,datetime
R=Path(__file__).resolve().parent; P=R.parents[2]
OLD=R.parent/'pdac_predicted_sr_20261105'; SYN=R.parent/'pdac_r4_evidence_synthesis_20261106'; SCO=P/'PharmState-Research/scoring/signature_validation_20261105'; DEP=P/'PharmState-Research/expression/GSE217956'
sys.path[:0]=[str(DEP/'.validation_deps'),str(DEP/'.scipy_compat')]
import numpy as np,pandas as pd
from scipy import sparse
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for x in iter(lambda:f.read(8*1024*1024),b''):h.update(x)
 return h.hexdigest()
def jsave(p,obj):Path(p).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def event(stage,status,skills,inputs,outputs,detail):
 with (R/'activity_log.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(utc=now(),stage=stage,status=status,skills=[dict(path=str(P/'.agents/skills'/s/'SKILL.md'),sha256=sha(P/'.agents/skills'/s/'SKILL.md')) for s in skills],inputs=inputs,outputs=outputs,detail=detail,supervision='Local actual record: this branch is not in registry; no self-enrollment, cross-thread messages or external notification.'),ensure_ascii=False)+'\n')
def readX(sid):
 f=SCO/'inputs'/sid; genes=(f/'genes.txt').read_text(encoding='utf-8').splitlines(); cells=(f/'cells.txt').read_text(encoding='utf-8').splitlines()
 x=np.fromfile(f/'x.bin',dtype='<f8');i=np.fromfile(f/'i.bin',dtype='<i4');p=np.fromfile(f/'p.bin',dtype='<i4')
 return sparse.csc_matrix((x,i,p),shape=(len(genes),len(cells))),genes,cells
META=P/'NEW/data/benchmark_candidates/PDAC_Krieger2021/derived_v2/pilot12_metadata.csv'

