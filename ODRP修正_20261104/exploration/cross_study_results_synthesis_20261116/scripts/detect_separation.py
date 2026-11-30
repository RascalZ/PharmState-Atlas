from __future__ import annotations
import hashlib, json, os, time
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import pandas as pd
from scipy.optimize import linprog

os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
ROOT=Path(__file__).resolve().parents[1]
os.chdir(ROOT)
PROTOCOL=json.loads(Path('protocol.json').read_text(encoding='utf-8'))
OPTS={'time_limit':30,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9}

def sha(p:Path)->str:
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()

def classify(x:np.ndarray,y:np.ndarray)->dict:
 assert x.ndim==2 and len(y)==len(x) and set(np.unique(y))<=set([0,1])
 scale=np.abs(x).max(axis=0)
 if not np.all(np.isfinite(x)) or not np.all(scale>0):return {'separation':'HOLD_BAD_DESIGN'}
 m=(2*y-1)[:,None]*(x/scale)
 n,p=m.shape
 t=time.monotonic()
 a=linprog(np.zeros(p),A_ub=-m,b_ub=-np.ones(n),bounds=[(None,None)]*p,method='highs',options=OPTS)
 result={'complete_status':int(a.status),'complete_message':str(a.message),'complete_s':round(time.monotonic()-t,4),'complete_min_margin':None,'weak_status':None,'weak_message':'','weak_s':None,'weak_min_margin':None,'weak_mean_margin':None}
 if a.status==0:
  margin=float(np.min(m@a.x));result['complete_min_margin']=margin
  result['separation']='COMPLETE_SEPARATION' if margin>=1-1e-7 else 'HOLD_INVALID_COMPLETE_RESIDUAL'
  return result
 if a.status!=2:
  result['separation']='HOLD_COMPLETE_SOLVER';return result
 t=time.monotonic()
 b=linprog(-np.mean(m,axis=0),A_ub=-m,b_ub=np.zeros(n),bounds=[(-1,1)]*p,method='highs',options=OPTS)
 result.update({'weak_status':int(b.status),'weak_message':str(b.message),'weak_s':round(time.monotonic()-t,4)})
 if b.status!=0:
  result['separation']='HOLD_WEAK_SOLVER';return result
 margins=m@b.x;low=float(np.min(margins));avg=float(np.mean(margins))
 result.update({'weak_min_margin':low,'weak_mean_margin':avg})
 if low < -1e-8 or avg < -1e-9:result['separation']='HOLD_INVALID_WEAK_RESIDUAL'
 elif avg>1e-7:result['separation']='QUASI_SEPARATION'
 elif avg<=1e-9:result['separation']='NO_SEPARATION_WITHIN_TOLERANCE'
 else:result['separation']='HOLD_NUMERICAL_AMBIGUITY'
 return result

def main()->None:
 freeze=json.loads(Path('checks/binary_freeze_receipt.json').read_text(encoding='utf-8'))
 assert sha(Path('protocol.json'))==freeze['protocol_sha256']
 x1=np.column_stack([np.ones(4),[-2.,-1.,1.,2.]])
 x2=np.column_stack([np.ones(4),[-1.,0.,0.,1.]])
 x3=np.column_stack([np.ones(4),[-1.,-1.,1.,1.]])
 fixtures=[('complete',x1,np.array([0,0,1,1]),'COMPLETE_SEPARATION'),('quasi',x2,np.array([0,0,1,1]),'QUASI_SEPARATION'),('overlap',x3,np.array([0,1,0,1]),'NO_SEPARATION_WITHIN_TOLERANCE')]
 tested=[]
 for label,x,y,expected in fixtures:
  actual=classify(x,y);tested.append({'fixture':label,'expected':expected,'actual':actual,'passed':actual['separation']==expected})
 ok=all(t['passed'] for t in tested)
 Path('checks/separation_fixtures.json').write_text(json.dumps({'all_passed':ok,'fixtures':tested},indent=2)+'\n',encoding='utf-8')
 cases=pd.read_csv('checks/event_reconstruction_64.csv',keep_default_na=False)
 assert len(cases)==64 and cases.case_id.is_unique
 columns=['(Intercept)','G','D1','D2','D3','C1','C2','C3']
 rows=[]
 started=datetime.fromisoformat(PROTOCOL['frozen_utc'])
 for c in cases.to_dict('records'):
  row={'case_id':c['case_id'],'reconstruction_status':c['reconstruction_status'],'case_sha256':'','separation':'','complete_status':None,'complete_message':'','complete_s':None,'complete_min_margin':None,'weak_status':None,'weak_message':'','weak_s':None,'weak_min_margin':None,'weak_mean_margin':None}
  if c['reconstruction_status']!='READY':row['separation']='HOLD_PRIOR_OR_RECONSTRUCTION'
  elif not ok:row['separation']='HOLD_DIAGNOSTIC_FIXTURES'
  elif (datetime.now(timezone.utc)-started).total_seconds()>PROTOCOL['resources']['wall_budget_hours']*3600:row['separation']='HOLD_WALL_BUDGET'
  else:
   try:
    path=Path(c['case_file']);row['case_sha256']=sha(path);data=pd.read_csv(path)
    assert all(col in data.columns for col in columns) and len(data)==int(c['n_S'])+int(c['n_R'])
    x=data[columns].to_numpy(dtype=float);y=data.y.to_numpy(dtype=int)
    assert sum(y[data.G.to_numpy()==1])==int(c['n_event_S']) and sum(y[data.G.to_numpy()==0])==int(c['n_event_R'])
    row.update(classify(x,y))
   except Exception as exc:row['separation']='HOLD_DIAGNOSTIC_EXCEPTION';row['weak_message']=repr(exc)
  rows.append(row)
  # Save every completed case; an interrupted run leaves the last checkpoint intact.
  pd.DataFrame(rows).to_csv('checks/separation_checkpoint.csv',index=False)
  print(c['case_id'],row['separation'],flush=True)
 result=pd.DataFrame(rows);assert len(result)==64 and result.case_id.is_unique
 result.to_csv('checks/separation_64.csv',index=False)
 Path('checks/separation_receipt.json').write_text(json.dumps({'utc':datetime.now(timezone.utc).isoformat(),'n_cases':len(result),'counts':result.separation.value_counts().to_dict(),'fixture_passed':ok,'protocol_sha256':freeze['protocol_sha256']},indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':main()
