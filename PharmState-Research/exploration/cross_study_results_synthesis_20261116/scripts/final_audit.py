from __future__ import annotations
import hashlib,json,os,re,sys
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1];os.chdir(ROOT)
PROJECT=ROOT.parent.parent.parent
def sha(p:Path)->str:
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def dump(path,obj):Path(path).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
started=datetime.now(timezone.utc)
lists=['inputs/stage1_source_manifest.json','inputs/binary_source_manifest.json','inputs/extra_source_manifest.json']
source_counts={};fail=[]
for name in lists:
 data=json.loads(Path(name).read_text(encoding='utf-8'));source_counts[name]=len(data)
 for z in data:
  p=Path(z['path'])
  if not p.is_file() or p.stat().st_size!=z['bytes'] or sha(p)!=z['sha256']:fail.append(str(p))
freeze=json.loads(Path('checks/binary_freeze_receipt.json').read_text(encoding='utf-8'))
stage1=json.loads(Path('checks/stage1_receipt.json').read_text(encoding='utf-8'))
assert sha(Path('protocol.json'))==freeze['protocol_sha256']
assert sha(Path('stage1/结论与证据对应表_模型前.csv'))==stage1['evidence_csv_sha256']
assert sha(Path('stage1/R1–R4_Results骨架_模型前.md'))==stage1['outline_sha256']
assert sha(Path('tables/R3_逐供者周期源数据.csv'))==stage1['cycle_source_sha256']
release=ROOT.parent.parent/'current_repair_release.json'
release_sha=sha(release)
assert release_sha=='db450df47f3435e31f17a63ededf6b810caa5815cc0ff28ea101fcc2be048944'
source_status={'utc':datetime.now(timezone.utc).isoformat(),'status':'PASS' if not fail else 'FAIL','source_counts':source_counts,'mismatch_count':len(fail),'mismatches':fail,'release_sha256':release_sha,'stage1_and_protocol_hashes_match':True,'scope':'frozen source lists; not a claim that unlisted workspace files were scanned'}
dump('checks/source_integrity_final.json',source_status)
assert not fail,fail

df=pd.read_csv('tables/共现二元模型_64项逐供者结果及诊断.csv')
assert len(df)==64 and not df.case_id.duplicated().any()
assert df.groupby('dataset_id').unit_id.nunique().to_dict()=={'GSE297148':4,'Krieger2021_PDAC':12}
assert df.groupby(['dataset_id','unit_id']).size().eq(4).all()
statuses=df.fit_status.value_counts().to_dict();assert statuses=={'ESTIMABLE':54,'HOLD_PRIOR_ZERO_EVENT':8,'HOLD_PRIOR_SUPPORT':2}
good=df[df.fit_status=='ESTIMABLE'].copy()
assert good.standardized_difference.notna().all() and good.conditional_M2.notna().all()
assert (np.sign(good.standardized_difference)==np.sign(good.conditional_M2)).all()
assert good.converged.astype(str).str.upper().eq('TRUE').all() and (good['rank']==8).all()
assert good.warnings.isna().all() and good.standardized_p_S.between(0,1,inclusive='neither').all() and good.standardized_p_R.between(0,1,inclusive='neither').all()
assert ((good.n_event_S<=1)|(good.n_event_R<=1)).sum()==9
assert ((good.n_event_S<=2)|(good.n_event_R<=2)).sum()==13
holds=df[df.fit_status=='HOLD_PRIOR_ZERO_EVENT']
assert ((holds.n_event_S==0)|(holds.n_event_R==0)).all() and holds.raw_S_minus_R.notna().all() and holds.standardized_difference.isna().all()
assert df[df.fit_status=='HOLD_PRIOR_SUPPORT'].standardized_difference.isna().all()
p100=df[(df.unit_id=='p100')&(df.variant=='fixed_full')].set_index('method')
assert abs(p100.loc['ucell_signed','standardized_difference']-(-0.0054226244346652))<1e-12
assert abs(p100.loc['bcs','standardized_difference']-0.0381575009214014)<1e-12
rec=json.loads(Path('checks/event_reconstruction_receipt.json').read_text(encoding='utf-8'))
assert rec['n_threshold_rows']==186 and rec['n_restored_cases']==12
ta=pd.read_csv('checks/threshold_precision_audit.csv');assert len(ta)==186 and ta.abs_delta.max()<=1e-12
assert (ta.prior_ties==ta.rebuilt_ties).all() and (ta.prior_low_S==ta.rebuilt_low_S).all() and (ta.prior_low_R==ta.rebuilt_low_R).all()
fixture=json.loads(Path('checks/separation_fixtures.json').read_text(encoding='utf-8'));assert fixture['all_passed'] and len(fixture['fixtures'])==3
sep=pd.read_csv('checks/separation_64.csv');assert (sep.separation=='NO_SEPARATION_WITHIN_TOLERANCE').sum()==54
ind=json.loads(Path('checks/independent_standardization_receipt.json').read_text(encoding='utf-8'));assert ind['n_checked']==54 and ind['max_abs_error']<1e-10
summary=pd.read_csv('tables/共现二元模型_同供者汇总.csv');assert len(summary)==8 and summary.n_paired.sum()==54 and (summary.n_HOLD_prior_support+summary.n_HOLD_prior_zero_event+summary.n_HOLD_other+summary.n_paired==summary.n_planned).all()
versions=pd.read_csv('tables/两程序版本_相同供者二元模型汇总.csv');assert len(versions)==4 and sorted(versions.n_matched_donors.tolist())==[4,4,8,8]

ev=pd.read_csv('结论与证据对应表.csv').fillna('');assert len(ev)==164 and ev['证据ID'].is_unique and all(Path(s).is_file() for s in ev['实际来源文件'])
draft=Path('R1–R4_Results整合初稿.md').read_text(encoding='utf-8');refs=set(re.findall(r'(?<![A-Za-z0-9])E\d{3}\b',draft));assert refs<=set(ev['证据ID'])
assert all(('## R'+str(i)) in draft for i in range(1,5))
assert '0/24' in draft and '0/9' in draft and '9 个位置' in draft and '15/16' in draft
cycle=pd.read_csv('tables/R3_逐供者周期源数据.csv');assert len(cycle)==228 and not cycle.duplicated(['dataset_id','donor_id','signature_id','method']).any()
assert len(pd.read_csv('tables/R3_首轮六药周期完整表.csv'))==60
assert len(pd.read_csv('tables/plot_R3_donor_points.csv'))==228 and len(pd.read_csv('tables/plot_R3_denominators.csv'))==36 and len(pd.read_csv('tables/plot_R4_full_donors.csv'))==32
required=['R1–R4_Results整合初稿.md','结论与证据对应表.csv','共现二元模型_冻结方案.md','protocol.json','图注及图表来源.md','核对与局限.md','大白话总结.md','figures/Fig_R3_cycle_donors.pdf','figures/Fig_R3_cycle_donors.png','figures/Fig_R4A_observed_donors.pdf','figures/Fig_R4A_observed_donors.png','figures/Fig_R4B_model_comparison.pdf','figures/Fig_R4B_model_comparison.png']
for name in required:assert Path(name).is_file() and Path(name).stat().st_size>0,name
for name in required:
 if name.endswith('.pdf'):assert Path(name).read_bytes().startswith(b'%PDF')
 if name.endswith('.png'):assert Path(name).read_bytes().startswith(b'\x89PNG\r\n\x1a\n')
for doc in ['图注及图表来源.md','核对与局限.md','大白话总结.md']:
 text=Path(doc).read_text(encoding='utf-8')
 for link in re.findall(r'\]\(([^)]+)\)',text):
  if '://' not in link and not link.startswith('#'):assert Path(link).is_file(),(doc,link)

skill_paths=[PROJECT/'.agents/skills/statistical-analysis/SKILL.md',PROJECT/'.agents/skills/scientific-writing/SKILL.md',PROJECT/'.agents/skills/scientific-visualization/SKILL.md',Path('C:/Users/Hp/.codex/plugins/cache/openai-primary-runtime/spreadsheets/26.1112.11011/skills/spreadsheets/SKILL.md')]
assert all(x.is_file() for x in skill_paths)
entry={'event_id':'cross_study_synthesis_20261116_completed','utc':datetime.now(timezone.utc).isoformat(),'phase':'bounded binary check and Results delivery audit','skills':[{'path':str(x),'sha256':sha(x),'actual_use':'CSV delivery guidance read; no spreadsheet workbook created' if i==3 else ['frozen statistical analysis and independent numerical checks','R1-R4 evidence-bound manuscript','donor-level plot and HOLD visibility'][i]} for i,x in enumerate(skill_paths)],'inputs':['protocol.json','inputs/binary_source_manifest.json','actual prior results and fixed 64 positions'],'outputs':required+['tables/共现二元模型_64项逐供者结果及诊断.csv'],'acceptance':{'status':'NUMERIC_AND_DELIVERY_CHECKS_PASSED','n_planned':64,'n_estimable':54,'n_hold':10,'scientific_release':'unchanged','human_scientific_review':'pending','drug_response_validated':False},'notification':'local only; no Feishu or other-session contact'}
log=Path('activity_log.jsonl');existing=log.read_text(encoding='utf-8')
if entry['event_id'] not in existing:
 with log.open('a',encoding='utf-8') as f:f.write(json.dumps(entry,ensure_ascii=False)+'\n')
audit={'utc':datetime.now(timezone.utc).isoformat(),'status':'PASS_DELIVERY_AND_NUMERIC_CHECKS_ONLY','source_manifest_counts':source_counts,'source_mismatches':0,'release_sha256_unchanged':release_sha,'stage1_completed_before_freeze':True,'planned_positions':64,'fit_status_counts':statuses,'all_54_paired_directions_match_old_linear':True,'one_group_1_event_positions':9,'one_group_at_most_2_events_positions':13,'threshold_rows_reproduced':186,'threshold_precision_recovered_positions':12,'separation_fixtures_passed':True,'standardization_54_max_abs_difference':ind['max_abs_error'],'evidence_rows':len(ev),'cycle_donor_rows':len(cycle),'six_drug_cycle_rows':60,'figure_count':3,'figures_viewed_manually':True,'no_new_P_q_CI':True,'independent_study_samples_pooled':False,'prior_0_24_and_0_9_preserved':True,'no_other_session_or_feishu_contact':True,'scientific_release_or_drug_efficacy_validated':False,'human_scientific_review':'pending','elapsed_minutes_since_freeze':round((datetime.now(timezone.utc)-datetime.fromisoformat(json.loads(Path('protocol.json').read_text(encoding='utf-8'))['frozen_utc'])).total_seconds()/60,2),'task_bytes':sum(p.stat().st_size for p in ROOT.rglob('*') if p.is_file()),'audit_seconds':round((datetime.now(timezone.utc)-started).total_seconds(),2)}
dump('checks/final_audit.json',audit)
files=[p for p in sorted(ROOT.rglob('*')) if p.is_file() and p!=ROOT/'manifest.json']
manifest={'utc':datetime.now(timezone.utc).isoformat(),'status':'DELIVERED_EXPLORATORY_NUMERIC_AUDIT_PASSED','file_count_excluding_manifest':len(files),'total_bytes_excluding_manifest':sum(p.stat().st_size for p in files),'files':[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files],'limitations':'Scientific author review pending; no claim of validated drug response or universal cancer effect.'}
dump('manifest.json',manifest)
print(json.dumps(audit,ensure_ascii=False,indent=2))
