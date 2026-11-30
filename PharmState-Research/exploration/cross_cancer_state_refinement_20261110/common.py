"""Local helpers only. Never imports the prior task's executable scripts."""
from pathlib import Path
import os,sys,json,hashlib,datetime,time
R=Path(__file__).resolve().parent;P=R.parents[2];B=P/'PharmState-Research';OLD=B/'exploration/cross_cancer_state_pilot_20261109'
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
sys.path[:0]=[str(B/'expression/GSE217956/.validation_deps'),str(B/'expression/GSE217956/.scipy_compat')]
import pandas as pd,numpy as np
SIGS={'sig-21304':('erlotinib','CTRP'),'sig-20898':('irinotecan','GDSC'),'sig-21426':('oxaliplatin','CTRP')}
METHODS=['ucell_signed','bcs'];PROGRAMS=['cycle_program','EMT_program','hypoxia_program','apoptosis_program']
VERSIONS=['common_raw4','common_raw4_remove_all11'];STUDIES=['Krieger2021_PDAC','GSE173278','GSE141946','GSE202263']
KEY=['dataset_id','stratum','signature_id','method','cohort','version','program','model']
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,obj):Path(p).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for z in iter(lambda:f.read(8388608),b''):h.update(z)
 return h.hexdigest()
def log(stage,**kw):
 with (R/'activity_log.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps({'utc':now(),'stage':stage,**kw},ensure_ascii=False)+'\n')
def budget():
 s=json.loads((R/'checks/task_start.json').read_text());assert time.time()-s['epoch']<36000,'RESOURCE_BUDGET_HOLD'
def frozen():
 receipt=json.loads((R/'checks/protocol_freeze.json').read_text());assert sha(R/'protocol.json')==receipt['sha256']
 return json.loads((R/'protocol.json').read_text(encoding='utf-8'))
