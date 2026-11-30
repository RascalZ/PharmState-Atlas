from common import *
assert (R/'报告.md').exists() and (R/'final_checks.json').exists()
files=[]
for p in sorted(R.rglob('*')):
    if not p.is_file() or p.name=='delivery_manifest.json' or '__pycache__' in p.parts:continue
    files.append(dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
jsave(R/'delivery_manifest.json',dict(utc=now(),root=str(R),n_files=len(files),total_bytes=sum(x['bytes'] for x in files),scope='All delivered source/data/results/logs except this self-referential manifest and Python bytecode caches',input_manifest_sha256=sha(R/'input_manifest.json'),decision_sha256=sha(R/'decision.json'),report_sha256=sha(R/'报告.md'),files=files))
print('DELIVERY_MANIFEST',len(files),round(sum(x['bytes'] for x in files)/1024**3,3),'GiB',flush=True)
