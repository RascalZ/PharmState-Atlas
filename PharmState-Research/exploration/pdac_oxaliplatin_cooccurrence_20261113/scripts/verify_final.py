from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

TASK=Path(__file__).resolve().parents[1]
EXP=TASK.parent
BASE=EXP.parent


def digest(path:Path)->str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for z in iter(lambda:f.read(4*1024*1024),b''):h.update(z)
    return h.hexdigest()


def main()->None:
    freeze=json.loads((TASK/'checks/freeze_receipt.json').read_text(encoding='utf-8'))
    protocol=json.loads((TASK/'protocol.json').read_text(encoding='utf-8'))
    manifest=json.loads((TASK/'manifest.json').read_text(encoding='utf-8'))
    assert digest(TASK/'protocol.json')==freeze['protocol_sha256']==manifest['protocol_sha256']
    assert digest(TASK/'inputs/frozen_input_manifest.csv')==protocol['input_manifest_sha256']
    source=pd.read_csv(TASK/'inputs/frozen_input_manifest.csv',keep_default_na=False)
    for r in source.itertuples(index=False):
        path=Path(r.path)
        assert path.is_file() and path.stat().st_size==int(r.bytes) and digest(path)==r.sha256,('source changed',str(path))
    for r in manifest['output_files']+manifest['source_and_check_files']+manifest['scripts']:
        path=TASK/r['path'];assert path.is_file() and digest(path)==r['sha256'],('delivery checksum changed',str(path))
    units=pd.read_csv(TASK/'inputs/units_ascii.csv')
    assert len(units)==16 and units.donor_id.nunique()==16
    for uid in units.unit_id:
        rr=json.loads((TASK/'inputs'/uid/'prepare_receipt.json').read_text(encoding='utf-8'))
        assert rr['status']=='PASS' and digest(TASK/'inputs'/uid/'normalized_selected.bin')==rr['normalized_selected_sha256']
    event=pd.read_csv(TASK/'results/逐供者共现完整表.csv')
    status=pd.read_csv(TASK/'results/供者共同支持与不可比较表.csv')
    gene=pd.read_csv(TASK/'results/逐供者逐基因贡献完整表.csv')
    dec=pd.read_csv(TASK/'results/程序效应逐基因分解核对.csv')
    assert len(event)==256 and len(status)==32 and len(gene)==17376 and len(dec)==96
    assert int((status.joint_status=='eligible').sum())==31 and int((status.joint_status=='HOLD').sum())==1
    assert digest(TASK/'results/event_data.csv')==digest(TASK/'results/逐供者共现完整表.csv')
    assert digest(TASK/'results/gene_membership.csv')==digest(TASK/'results/固定基因集逐基因重叠表.csv')
    for d in [event,status,gene,dec]:
        forbidden={'p_value','q_value','pvalue','qvalue','ci95_low','ci95_high','confidence_interval'}
        assert not ({str(c).lower() for c in d.columns}&forbidden)
    primary=event[(event.variant=='fixed_full')&(event.event=='joint_low')]
    independent=primary[(primary.dataset_id=='GSE297148')&(primary.method=='ucell_signed')]
    assert len(independent)==4 and (independent.conditional_M2>0).all() and (independent.raw_S_minus_R>0).all()
    p100=primary[(primary.unit_id=='p100')].set_index('method')
    assert p100.loc['ucell_signed','conditional_M2']<0<p100.loc['bcs','conditional_M2']
    valid=dec[dec.status=='eligible'];assert len(valid)==93 and (valid.max_abs_error<=1e-8).all()
    direct=json.loads((TASK/'checks/event_direct_lm_audit.json').read_text(encoding='utf-8'))
    assert direct['status']=='PASS_NUMERIC_ONLY' and direct['rows']==248 and direct['eligible_OLS']==232 and direct['conditional_HOLD']==16 and direct['max_direct_OLS_abs_delta']<1e-10
    previous=json.loads((EXP/'cross_cancer_independent_validation_20261110/repair_20261113/checks/delivery_audit.json').read_text(encoding='utf-8'))
    old=EXP/'cross_cancer_state_refinement_20261110/consistency_manifest.json'
    release=BASE/'current_repair_release.json'
    assert digest(old)==previous['old_results_manifest_sha256'] and digest(release)==previous['current_release_sha256']
    old_data=json.loads(old.read_text(encoding='utf-8'));facts={x['fact_id']:x for x in old_data['numeric_facts']}
    assert (facts['N001']['value'],facts['N001']['denominator'])==(0,9)
    assert (facts['N002']['value'],facts['N002']['denominator'])==(0,24)
    frozen_time=datetime.fromisoformat(protocol['frozen_utc']).timestamp()
    first_event=min(p.stat().st_mtime for p in (TASK/'results/per_unit_validated').glob('*_events.csv'))
    assert first_event>=frozen_time
    for p in (TASK/'figures').glob('*'):
        assert p.stat().st_size>1000
    disk_bytes=sum(p.stat().st_size for p in TASK.rglob('*') if p.is_file())
    assert disk_bytes<=protocol['budget']['task_disk_limit_GiB']*(1024**3)
    elapsed=(datetime.now(timezone.utc)-datetime.fromisoformat(protocol['frozen_utc'])).total_seconds()/3600
    assert elapsed<=protocol['budget']['wall_hours']
    audit={'utc':datetime.now(timezone.utc).isoformat(),'status':'PASS_DELIVERY_AND_NUMERIC_CHECKS_ONLY','protocol_sha256':freeze['protocol_sha256'],'freeze_before_outcomes':True,'frozen_source_files_rechecked_unchanged':len(source),'units_and_individual_binary_hashes_rechecked':len(units),'output_and_script_hashes_rechecked':len(manifest['output_files'])+len(manifest['source_and_check_files'])+len(manifest['scripts']),'complete_rows':{'events':len(event),'support':len(status),'gene_contributions':len(gene),'decompositions':len(dec)},'direct_lm_fit_audited_rows':direct['rows'],'direct_lm_max_abs_difference':direct['max_direct_OLS_abs_delta'],'old_result_gates':'0/24 and 0/9 preserved; previous manifest checksum matched','release_sha256':digest(release),'task_bytes':disk_bytes,'elapsed_hours_since_freeze':elapsed,'RAM_peak':'not measured; no claim of measured peak','human_scientific_review':'pending','new_p_q_CI':False,'full_scientific_release_or_drug_response_validation':False,'external_messages_sent':False}
    audit_path=TASK/'checks/final_acceptance.json'
    audit_path.write_text(json.dumps(audit,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    (TASK/'logs/final_acceptance_20261113.txt').write_text('PASS_DELIVERY_AND_NUMERIC_CHECKS_ONLY\n'+json.dumps(audit,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    manifest['final_acceptance']={'path':'checks/final_acceptance.json','sha256':digest(audit_path),'status':audit['status']}
    (TASK/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    event={'event_id':'pdac_cooccurrence_20261113_final_audit','utc':audit['utc'],'phase':'delivery and source preservation audit','acceptance':{'status':'numeric_pass_scientific_review_pending','evidence':'checks/final_acceptance.json'},'inputs':['inputs/frozen_input_manifest.csv','manifest.json','previous independent validation audit'],'outputs':['checks/final_acceptance.json'],'external_messages':'none'}
    logfile=TASK/'activity_log.jsonl';lines=[line for line in logfile.read_text(encoding='utf-8').splitlines() if line.strip() and json.loads(line).get('event_id')!=event['event_id']];lines.append(json.dumps(event,ensure_ascii=False));logfile.write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps(audit,ensure_ascii=False,indent=2),flush=True)


if __name__=='__main__':main()
