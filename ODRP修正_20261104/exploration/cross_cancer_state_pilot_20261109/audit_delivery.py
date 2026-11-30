"""Check existing deliverables and reported numbers; never rerun scientific analysis."""
from pathlib import Path
import json,hashlib,datetime,time,re
import pandas as pd
import numpy as np
R=Path(__file__).resolve().parent
checks=[]
def check(name,condition):
    checks.append({'name':name,'pass':bool(condition)})
    if not condition:raise AssertionError(name)
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(8388608),b''):h.update(b)
    return h.hexdigest()
def save(f,x):(R/f).write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
E=pd.read_csv(R/'tables/evidence_all.csv');Q=pd.read_csv(R/'五套数据分工与资格表.csv');L=pd.read_csv(R/'tables/donor_label_stability.csv')
expected={
 'Krieger2021_PDAC':(12,12,46693,[12]*6),
 'GSE173278':(10,57,35395,[7,7,5,7,7,7]),
 'GSE141946':(3,8,38602,[2,3,1,3,3,2]),
 'GSE202263':(5,7,5743,[3]*6),
 'GSE120065':(4,7,616,[0]*6)}
drugs=['5-fu','erlotinib','gemcitabine','irinotecan','oxaliplatin','paclitaxel']
for ds,(n,u,c,ns) in expected.items():
    q=Q[Q.dataset_id==ds].iloc[0];check(ds+'_reported_registry',(q.total_donors,q.registered_culture_units,q.registered_cells)==(n,u,c))
    for drug,nf in zip(drugs,ns):
        a=E[E.is_main&E.primary_signature&(E.dataset_id==ds)&(E.drug==drug)]
        check(ds+drug+'_reported_actual_donors',len(a)==16 and a.n_eligible_donors.eq(nf).all())
check('CRC_allowed_use_clear',Q[Q.dataset_id=='GSE120065'].allowed_use.iloc[0]=='metadata and method-boundary review only; scoring and state comparisons HOLD')
key=['dataset_id','stratum','signature_id','method','program','version']
check('all1760_unique_rows',len(E)==1760 and not E.duplicated(key).any())
check('main_and_background_880_each',sum(E.is_main)==880 and sum(~E.is_main)==880)
check('240_primary_common_rows',len(pd.read_csv(R/'tables/main_panel_all240.csv'))==240)
check('unit_row_count',len(pd.read_csv(R/'tables/unit_effects_all_planned.csv'))==16016)
check('donor_row_count',len(pd.read_csv(R/'tables/donor_effects.csv'))==7216)
A=pd.read_csv(R/'tables/all24_observation_qualification.csv')
check('no_qualified_candidates',len(A)==24 and A.classification.eq('exploratory_not_qualified').all())
for ds in ['Krieger2021_PDAC','GSE173278']:
    for drug,sgn,n in [('erlotinib',-1,12 if ds=='Krieger2021_PDAC' else 7),('irinotecan',1,12 if ds=='Krieger2021_PDAC' else 7),('oxaliplatin',1,12 if ds=='Krieger2021_PDAC' else 7)]:
        a=E[E.is_main&E.primary_signature&(E.dataset_id==ds)&(E.drug==drug)&(E.program=='cycle_program')]
        check(ds+drug+'_cycle_all_methods_versions_all_donors',len(a)==4 and (np.sign(a.mean_S_minus_R)==sgn).all() and a.same_as_mean_direction.eq(n).all())
for method,q in [('ucell_signed',.056818),('bcs',.069444)]:
    a=E[E.is_main&E.primary_signature&(E.dataset_id=='GSE173278')&(E.method==method)&(E.version=='common_raw4')]
    check(method+'_GBM_main_q',round(a.new_family_BH_q.min(),6)==q and not (a.new_family_BH_q<=.05).any())
alt=E[(E.dataset_id=='GSE173278') & (E.new_family_BH_q<=.05)]
check('only_two_GBM_alternative_q_passes',len(alt)==2 and alt.signature_id.eq('sig-20902').all() and alt.method.eq('ucell_signed').all() and set(alt.program)=={'cycle_program','hypoxia_program'} and alt.n_eligible_donors.eq(8).all())
for ds,num,n in [('Krieger2021_PDAC',.101,12),('GSE173278',.179,7),('GSE141946',.169,2),('GSE202263',.242,3)]:
    a=L[L.is_main&(L.dataset_id==ds)&(L.kind=='source')&(L.signature_id=='sig-21250')&(L.method=='bcs')].mean_unit_S_jaccard.dropna()
    check(ds+'_reported_source_Jaccard',len(a)==n and round(a.median(),3)==num)
direction=pd.read_csv(R/'tables/input_removal_direction_counts.csv')
check('reported_retention',[int(direction.loc[direction.dataset_id==d,'retained'].iloc[0]) for d in expected]==[86,86,84,83,0])
check('CRC_not_counted_negative',direction[direction.dataset_id=='GSE120065'].unavailable.iloc[0]==88)
audit=json.loads((R/'checks.json').read_text(encoding='utf-8'))
check('scientific_numerical_audit_pass',audit['n_checks']==12314 and audit['n_fail']==0 and audit['n_pass']==12314)
claims=pd.read_csv(R/'结论—证据对应表.csv');report=(R/'首轮结论与下一步.md').read_text(encoding='utf-8')
manifest=json.loads((R/'checks/report_evidence_manifest.json').read_text(encoding='utf-8'))
for evidence in manifest['evidence']:check('evidence_hash_'+evidence['evidence_id'],sha(evidence['path'])==evidence['sha256'])
seen=[]
for line in report.splitlines():
    m=re.search(r'\[claim:(C\d+)\]',line)
    if m:
        cid=m.group(1);seen.append(cid);clean=re.sub(r'\[(?:claim|evidence):[^\]]+\]','',line);h=hashlib.sha256(' '.join(clean.split()).encode()).hexdigest()
        cr=claims[claims.claim_id==cid].iloc[0];check('claim_hash_'+cid,h==cr.claim_text_sha256)
        check('claim_evidence_'+cid,','.join(re.search(r'\[evidence:([^\]]+)\]',line).group(1).split(','))==cr.evidence_ids)
check('all_claims_in_report',len(seen)==21 and len(set(seen))==21 and set(seen)==set(claims.claim_id))
check('no_human_verification_claim',not claims.human_verified.any() and manifest['submission_ready'] is False)
for p in R.glob('*.md'):
    text=p.read_text(encoding='utf-8')
    for dest in re.findall(r'\]\(<([^>]+)>\)',text):
        if re.match(r'^[A-Za-z]:/',dest):check('local_link_'+p.name+'_'+Path(dest).name,Path(dest).exists())
for stem in ['Fig1_eligibility_donors','Fig2_donor_effects','Fig3_method_source_sensitivity','Fig4_overlap_comparability']:
    for ext,magic in [('png',b'\x89PNG\r\n\x1a\n'),('pdf',b'%PDF-')]:
        p=R/'figures'/f'{stem}.{ext}'
        with p.open('rb') as f:check(stem+'.'+ext,p.stat().st_size>1000 and f.read(len(magic))==magic)
refs=pd.read_csv(R/'评分与标签来源清单.csv')
check('all91_score_provenance',len(refs)==91 and not refs.unit_id.duplicated().any())
check('score_provenance_status_counts',refs.status.value_counts().to_dict()=={'NEW_FIXED_ADAPTER':42,'HOLD_NOT_SCORED':37,'REUSED_NO_NEW_SCORE_OR_LABELS':12})
for p in R.glob('*.py'):compile(p.read_text(encoding='utf-8'),str(p),'exec')
check('python_scripts_parse',True)
now=datetime.datetime.now(datetime.timezone.utc)
save('checks/delivery_audit.json',{'utc':now.isoformat(),'status':'PASS_DELIVERY_AND_REPORT_CHECKS','n_checks':len(checks),'n_fail':0,'checks':checks,'not_claimed':'human manuscript approval, clinical validity or causal interpretation'})
start=json.loads((R/'checks/runtime_start.json').read_text(encoding='utf-8'))
seconds=time.time()-start['epoch'];files=[p for p in R.rglob('*') if p.is_file()]
save('checks/completion_receipt.json',{'utc':now.isoformat(),'status':'FIRST_ROUND_COMPLETE_STOPPED','first_adaptation_utc':start['utc'],'wall_seconds_first_adaptation_to_delivery_audit':round(seconds,1),'wall_hours':round(seconds/3600,4),'approved_wall_budget_hours':10,'budget_exceeded':seconds>36000,'bytes_in_task_directory_at_receipt':sum(p.stat().st_size for p in files),'peak_RSS':'not monitored; 2 GiB was a planned target, not a measured peak','n_new_score_units':42,'n_reused_PDAC_units':12,'n_planned_HOLD_units':37,'complete_evidence_rows':1760,'figure_count':4,'qualified_new_candidates':0,'next_round_started':False,'external_messages_or_Feishu_changes':False,'scientific_release':'unchanged HOLD','no_analyses_to_fill_time':True})
with (R/'activity_log.jsonl').open('a',encoding='utf-8') as f:
    f.write(json.dumps({'utc':now.isoformat(),'stage':'complete_first_round_delivery','actual_skills':['statistical-analysis','anndata','get-available-resources','database-lookup','scientific-visualization','scientific-writing'],'outputs':['首轮结论与下一步.md','跨研究_药物_状态_证据表.csv','figures','checks.json','checks/delivery_audit.json'],'acceptance':'12314 numerical/scope checks plus delivery checks; first-round complete; zero qualified new candidates; no efficacy acceptance','stopped':True},ensure_ascii=False)+'\n')
print('DELIVERY_AUDIT_PASS',len(checks),'elapsed_hours',round(seconds/3600,3),flush=True)
# Hash finished task files, excluding the manifest itself and disposable interpreter caches.
rows=[]
for p in sorted(R.rglob('*')):
    if not p.is_file() or '__pycache__' in p.parts or p.name=='交付文件清单.csv':continue
    rows.append({'path':str(p),'relative_path':str(p.relative_to(R)),'bytes':p.stat().st_size,'sha256':sha(p)})
pd.DataFrame(rows).to_csv(R/'交付文件清单.csv',index=False,encoding='utf-8-sig')
print('FINAL_MANIFEST',len(rows),'files',flush=True)
