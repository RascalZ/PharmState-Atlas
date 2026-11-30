from __future__ import annotations
import hashlib,json
from datetime import datetime,timezone
from pathlib import Path

TASK=Path(__file__).resolve().parents[1]

def sha(p:Path)->str:
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()

def main()->None:
 p=json.loads((TASK/'protocol.json').read_text(encoding='utf-8'));r=json.loads((TASK/'checks/binary_freeze_receipt.json').read_text(encoding='utf-8'))
 assert sha(TASK/'protocol.json')==r['protocol_sha256']
 mapping={'manifest':'inputs/binary_source_manifest.json','previous_events':'inputs/previous_events.csv','previous_thresholds':'inputs/previous_thresholds.csv','units':'inputs/units_ascii.csv','derived_gene_sets':'inputs/derived_diagnostic_gene_sets.json','gene_axis':'inputs/selected_gene_union.txt','ref_support_code':'scripts/ref_support_lib.R','ind_support_code':'scripts/ind_support_lib.R'}
 for k,rel in mapping.items():assert sha(TASK/rel)==p['frozen_inputs_sha256'][k],rel
 files=json.loads((TASK/'inputs/binary_source_manifest.json').read_text(encoding='utf-8'))
 for x in files:
  f=Path(x['path']);assert f.is_file() and f.stat().st_size==x['bytes'] and sha(f)==x['sha256'],str(f)
 out={'utc':datetime.now(timezone.utc).isoformat(),'status':'PASS_FROZEN_SOURCE_HASHES','n_sources':len(files),'protocol_sha256':r['protocol_sha256']}
 (TASK/'checks/binary_input_hashes.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
 print(json.dumps(out,ensure_ascii=False,indent=2),flush=True)
if __name__=='__main__':main()
