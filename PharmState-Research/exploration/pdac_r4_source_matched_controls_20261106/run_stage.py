from common import *
import time,os,subprocess,ctypes
phase=sys.argv[1];assert phase in ['calibration','full']
class Memory(ctypes.Structure):
    _fields_=[('length',ctypes.c_ulong),('load',ctypes.c_ulong),('total_phys',ctypes.c_ulonglong),('avail_phys',ctypes.c_ulonglong),('total_page',ctypes.c_ulonglong),('avail_page',ctypes.c_ulonglong),('total_virtual',ctypes.c_ulonglong),('avail_virtual',ctypes.c_ulonglong),('avail_extended',ctypes.c_ulonglong)]
def free_gib():
    m=Memory();m.length=ctypes.sizeof(m);ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m));return m.avail_phys/1024**3
extension=json.loads((R/'resource_extension.json').read_text(encoding='utf-8')) if (R/'resource_extension.json').exists() else None
budget_hours=extension['new_wall_clock_hours'] if extension else 4
def left():return json.loads((R/'execution_start.json').read_text())['epoch']+budget_hours*3600-time.time()
while not (R/'scoring_complete.json').exists():
    if left()<=0:raise RuntimeError('Scoring not complete within frozen resource budget')
    time.sleep(5)
assert sha(R/'protocol.json')==json.loads((R/'protocol_freeze.json').read_text())['sha256']
if phase=='full':
    a=json.loads((R/'calibration_check.json').read_text());assert a['status']=='PASS','Calibration gate not passed'
    assert a['estimated_two_worker_remaining_seconds_q75']<left(),'Resource estimate exceeds authorized budget'
    assert a['run_code_sha256'] in ([extension['original_pipeline_sha256'],extension['extended_pipeline_sha256']] if extension else [sha(R/'run_pipeline.R')])
    if extension:assert sha(R/'run_pipeline.R')==extension['extended_pipeline_sha256'] and extension['scientific_code_unchanged_verified']
workers=2 if free_gib()>=1.8 else 1
while phase=='full' and workers==1 and a['q75_seconds']*(1644-20)>=left():
    if left()<a['estimated_two_worker_remaining_seconds_q75']:raise RuntimeError('Insufficient memory/remaining authorized runtime for full fixed controls')
    print('WAITING_FOR_MEMORY_RESERVE',round(free_gib(),3),'GiB; need1.8GiB to launch two workers',flush=True);time.sleep(30)
    workers=2 if free_gib()>=1.8 else 1
if phase=='full' and workers==1:
    assert a['q75_seconds']*(1644-20)<left(),'One-worker runtime cannot fit frozen budget'
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
event('paired_expression_and_pathway_'+phase,'started',['statistical-analysis','pathway-enrichment'],['pseudobulk/','protocol.json','run_pipeline.R'],['runs/','logs/'],f'{workers} R workers, one native thread each. Full all50 Hallmark in both backgrounds; no outcome-dependent filtering.')
procs=[];handles=[];start=time.time();last=0
for w in range(1,workers+1):
    log=(R/'logs'/f'pipeline_{phase}_{w}.log').open('w',encoding='utf-8');handles.append(log)
    procs.append(subprocess.Popen(['D:/Env/R-4.4.0/bin/Rscript.exe',str(R/'run_pipeline.R'),str(w),str(workers),phase],cwd=R,stdout=log,stderr=subprocess.STDOUT,env=env,creationflags=subprocess.CREATE_NO_WINDOW))
while any(p.poll() is None for p in procs):
    if time.time()-last>=30:
        free=free_gib();disk=sum(f.stat().st_size for f in R.rglob('*') if f.is_file())/1024**3
        record=dict(utc=now(),phase=phase,workers=workers,free_GiB=free,task_GiB=disk,remaining_budget_seconds=left(),n_receipts=len(list((R/'runs').glob('*/receipt.json'))))
        with (R/'logs/resources.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
        print('STAGE_PROGRESS',json.dumps(record),flush=True);last=time.time()
        if disk>20:
            for p in procs:
                if p.poll() is None:p.terminate()
            raise RuntimeError('Frozen20GiB disk limit exceeded; outputs retained')
    time.sleep(5)
for h in handles:h.close()
codes=[p.returncode for p in procs]
jsave(R/f'{phase}_execution.json',dict(utc=now(),phase=phase,workers=workers,exit_codes=codes,seconds=time.time()-start,run_code_sha256=sha(R/'run_pipeline.R'),protocol_sha256=sha(R/'protocol.json')))
assert all(c==0 for c in codes),(phase,codes)
if phase=='calibration':
    subprocess.run([sys.executable,str(R/'calibration_check.py')],cwd=R,env=env,check=True)
event('paired_expression_and_pathway_'+phase,'completed',['statistical-analysis','pathway-enrichment'],['protocol.json'],[f'{phase}_execution.json','runs/','logs/'],'Worker completion only. Scientific interpretation requires frozen complete reference comparison and PDO checks.')
print('STAGE_COMPLETE',phase,flush=True)
