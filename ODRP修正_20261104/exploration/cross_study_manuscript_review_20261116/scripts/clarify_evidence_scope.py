"""Clarify the difference between tracing all E rows and reviewing C claims."""
from pathlib import Path
import csv
import re
import shutil
import json

task = Path(__file__).resolve().parents[1]
review = task / '结论审查与修改表.csv'
ledger = task / 'sources/旧证据164项来源定位.csv'
backup = task / 'sources/旧证据164项来源定位_初版.csv'
if not backup.exists():
    shutil.copy2(ledger, backup)
with review.open(encoding='utf-8-sig', newline='') as f:
    claims = list(csv.DictReader(f))
with ledger.open(encoding='utf-8-sig', newline='') as f:
    items = list(csv.DictReader(f))
assert len(items) == 164 and len(claims) == 53
lookup = {}
for c in claims:
    for e in re.findall(r'E\d{3}', c['证据编号']):
        lookup.setdefault(e, []).append(c['结论编号'])
for row in items:
    refs = lookup.get(row['证据ID'], [])
    row['本轮关联主结论'] = ','.join(refs)
    row['自动定位状态'] = ('源文件已读；列出的主结论见C审查及静态检查' if refs else
                       '源文件已读；非C表直接关联的条目保留原定位，不声称逐条主文数值复核')
with ledger.open('w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(items[0]))
    w.writeheader()
    w.writerows(items)
receipt = {'evidence_rows': len(items), 'source_files_opened': True,
           'rows_directly_linked_to_claims': len(lookup),
           'rows_traced_but_not_directly_linked_to_claims': len(items)-len(lookup),
           'scope': 'locating source is not equivalent to value review or human scientific verification'}
(task/'checks/evidence_scope_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False,indent=2))
