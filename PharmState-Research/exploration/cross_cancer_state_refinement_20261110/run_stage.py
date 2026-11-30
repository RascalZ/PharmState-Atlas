from common import *
import subprocess
stage=sys.argv[1];budget()
scripts={'support':'prepare_support.R','check':'fit_models.R','fit':'fit_models.R'}
assert stage in scripts
if stage=='support':assert not(R/'protocol.json').exists()
else:
 cfg=frozen()
 for z in cfg['frozen_inputs']:
  assert sha(R/z['relative_path'])==z['sha256'],('changed frozen input',z['relative_path'])
args=[r'D:\Env\R-4.4.0\bin\Rscript.exe',scripts[stage]]
if stage!='support':args.append(stage)
log('stage_started',name=stage)
with (R/'logs'/(stage+'.log')).open('w',encoding='utf-8') as f:
 p=subprocess.run(args,cwd=R,stdout=f,stderr=subprocess.STDOUT,timeout=36000)
save(R/'checks'/(stage+'_process.json'),{'utc':now(),'returncode':p.returncode,'args':args,'cwd':str(R)})
print('STAGE_EXIT',stage,p.returncode,flush=True);assert p.returncode==0
