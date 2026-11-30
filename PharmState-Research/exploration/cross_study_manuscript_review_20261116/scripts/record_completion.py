"""Record local completion, then inventory task artifacts. No external actions."""
from pathlib import Path
import datetime
import hashlib
import json

task=Path(__file__).resolve().parents[1]
audit=json.loads((task/'checks/final_audit.json').read_text(encoding='utf-8'))
assert audit['status']=='PASS' and audit['human_scientific_review']=='PENDING'
log=task/'activity_log.jsonl'
events=[json.loads(line) for line in log.read_text(encoding='utf-8').splitlines() if line.strip()]
event_id='cross_study_manuscript_review_20261116_completed'
if not any(e.get('event_id')==event_id for e in events):
    event={'event_id':event_id,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
           'phase':'author-side evidence review and manuscript drafting',
           'actual_skills':['project peer-review','project scientific-writing'],
           'input_scope':'prior release and errata; prior E001–E164 links and source results; actual scripts/protocols/logs; targeted public documentation',
           'outputs':['结论审查与修改表.csv','Results_审查修订稿.md','Methods_初稿.md','Discussion_初稿.md',
                      '图表安排与图注.md','缺口与待确认清单.md','审稿结论_大白话.md','核对记录及来源清单.md',
                      'sources/','tables/','figures/','checks/'],
           'acceptance':{'local_final_static_checks':'22/22 PASS','prior_value_and_source_checks':'58/58 PASS',
                         'reviewed_main_claims':53,'source_rows_traced':164,'researcher_review':'pending',
                         'scientific_release':'unchanged; scientific gate not lifted'},
           'open_issues':['GSE297148 GEO/SRA access conflict','0110 specific histology','data permissions and ethical statements'],
           'scientific_analysis':'none run; existing evidence only',
           'communications':'local only; no Feishu or other chat',
           'journal_or_submission':'not selected and no submission performed'}
    with log.open('a',encoding='utf-8') as f:f.write(json.dumps(event,ensure_ascii=False)+'\n')
manifest=task/'checks/artifact_manifest_sha256.json'
paths=sorted(p for p in task.rglob('*') if p.is_file() and p!=manifest)
records=[{'path':p.relative_to(task).as_posix(),'bytes':p.stat().st_size,
          'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in paths]
manifest.write_text(json.dumps({'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
                                'files':records,'scope':'task directory only; not a whole-workspace audit'},
                               ensure_ascii=False,indent=2),encoding='utf-8')
print(f'Completion recorded; {len(records)} task artifacts inventoried.')
