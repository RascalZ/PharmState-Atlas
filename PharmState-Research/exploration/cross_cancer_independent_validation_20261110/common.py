"""Local task utilities only. No import of earlier executable analyses."""
from pathlib import Path
import os,sys,json,hashlib,datetime,time
R=Path(__file__).resolve().parent;P=R.parents[2];B=P/'PharmState-Research';PREV=B/'exploration/cross_cancer_state_refinement_20261110';PILOT=B/'exploration/cross_cancer_state_pilot_20261109'
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
sys.path[:0]=[str(B/'expression/GSE217956/.validation_deps'),str(B/'expression/GSE217956/.scipy_compat')]
import pandas as pd,numpy as np
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8388608),b''):h.update(b)
 return h.hexdigest()
def log(stage,**kw):
 with (R/'activity_log.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps({'utc':now(),'stage':stage,**kw},ensure_ascii=False)+'\n')
SIGS={'sig-21304':('erlotinib','CTRP'),'sig-20898':('irinotecan','GDSC'),'sig-21426':('oxaliplatin','CTRP')}
PROGRAMS=['cycle_program','EMT_program','hypoxia_program','apoptosis_program']
