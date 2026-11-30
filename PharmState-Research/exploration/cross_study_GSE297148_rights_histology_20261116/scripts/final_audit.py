"""Static provenance, manuscript scope and presentation checks; no model execution."""
from pathlib import Path
from datetime import datetime,timezone
from urllib.parse import unquote
import csv,hashlib,json,re,struct

task=Path(__file__).resolve().parents[1]
old=task.parent/'cross_study_manuscript_review_20261116'
rev=task/'revised'
checks=[]
def ck(name,ok,detail):checks.append({'check':name,'pass':bool(ok),'detail':detail})
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def readcsv(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

contract=json.loads((task/'retrieval_contract.json').read_text(encoding='utf-8'))
changed=[p for p,h in contract['baseline_sha256'].items() if not Path(p).is_file() or digest(Path(p))!=h]
ck('prior_manuscript_release_and_skills_unchanged',not changed,changed)
files=['README.md','GSE297148许可与0110组织学查证报告.md','补充结论审查与修改表.csv',
       'activity_log.jsonl','revised/Results_审查修订稿.md','revised/Methods_初稿.md',
       'revised/Discussion_初稿.md','revised/图表安排与图注.md','revised/缺口与待确认清单.md',
       'revised/审稿结论_大白话.md','revised/结论审查与修改表.csv',
       'sources/authoritative_followup.json','sources/public_metadata_probe.json',
       'sources/official_policy_checks.json','checks/visual_review.md']
missing=[x for x in files if not (task/x).is_file() or not (task/x).stat().st_size]
ck('deliverables_present',not missing,missing)

probe=json.loads((task/'sources/public_metadata_probe.json').read_text(encoding='utf-8'))
heads=[x for x in probe['requests'] if x['label']=='GEO_H5AD_HEAD']
ck('GEO_four_files_HEAD_and_lengths',len(heads)==4 and all(x.get('status_code')==200 and
   str(x['local_size_bytes'])==x.get('content_length') for x in heads),
   '4/4 HTTPS HEAD 200 and lengths match; remote byte identity not tested')
local=json.loads((task/'checks/本地文件溯源核对.json').read_text(encoding='utf-8'))
ck('four_local_files_match_prior_SHA256',local['result']=='PASS' and len(local['records'])==4 and
   all(r['local_sha256_matches_prior'] and not r['remote_byte_identity_tested'] for r in local['records']),
   '4/4 local hash matched earlier analysis input; no remote hashing')

follow=json.loads((task/'sources/authoritative_followup.json').read_text(encoding='utf-8'))
lookup={x['label']:x for x in follow['requests']}
gd=lookup['GDC_four_exact_case_diagnoses']['response']['data']
cases={x['submitter_id']:x for x in gd['hits']}
ids=['HCM-BROD-0110-C25','HCM-CSHL-0073-C25','HCM-CSHL-0078-C25','HCM-CSHL-0089-C25']
diag=cases.get(ids[0],{}).get('diagnoses',[])
ck('GDC_four_exact_cases_and_0110_NOS',gd['pagination']['total']==4 and set(cases)==set(ids) and
   len(diag)==1 and diag[0]['primary_diagnosis']=='Adenocarcinoma, NOS' and diag[0]['morphology']=='8140/3',
   '4/4 exact identifiers; 0110 Adenocarcinoma NOS / 8140/3')
ck('GDC_three_other_cases_include_ductal_record',all(any(d.get('morphology')=='8500/3' for d in
   cases[i]['diagnoses']) for i in ids[1:]), 'case lists may include multiple diagnoses; no sample-level reassignment')

soft=[lookup['GEO_SOFT_'+a] for a in ['GSE297148','GSM8984694','GSM8984696']]
ck('GEO_SOFT_public',all(x['status_code']==200 and x.get('marker_found') and
   any('Public on Mar 30 2026' in l for l in x['selected_lines']) for x in soft), 'series and both samples')
sra=lookup['SRA_esummary_two_UIDs']['response']['result']
experiments=[];runs=[];study_names=[]
for uid in sra['uids']:
 z=sra[uid];ex=re.search(r'<Experiment acc="([^"]+)"[^>]*status="([^"]+)"',z['expxml'])
 st=re.search(r'<Study acc="([^"]+)" name="([^"]+)"',z['expxml'])
 experiments.append((ex.group(1),ex.group(2)) if ex else None)
 study_names.append(st.group(2) if st else '')
 runs.extend(re.findall(r'<Run\s+[^>]+/>',z['runs']))
ck('SRA_structured_public_and_study_text_conflict',set(experiments)=={('SRX28791294','public'),('SRX28791296','public')}
   and len(runs)==10 and all('is_public="true"' in r and 'static_data_available="true"' in r for r in runs)
   and all('private' in s and '2029' in s for s in study_names),
   '2 public experiment records, 10 public run records; Study.name contains private/2029')
pol=json.loads((task/'sources/official_policy_checks.json').read_text(encoding='utf-8'))
pr={r['label']:r for r in pol['records']}
ck('NCBI_policy_directly_read',pr['NCBI_molecular_policy']['http_status']==200 and
   all(pr['NCBI_molecular_policy']['markers'].values()), 'NCBI terms plus third-party rights caveat')
ck('HCMI_direct_guidance_and_acknowledgment',all(pr[k]['http_status']==200 and all(pr[k]['markers'].values()) for k in
   ['HCMI_previous_guidance','NCI_HCMI_current_acknowledgment']), '2020 five-model guidance and current acknowledgment')
ck('FAQ_captcha_not_used_as_direct_support',pr['GEO_FAQ']['captcha'] and
   '触发验证码' in (task/'GSE297148许可与0110组织学查证报告.md').read_text(encoding='utf-8'),
   'FAQ direct page unavailable; NCBI molecular policy directly available')

orig=old/'tables/Table1_数据资格与研究分母.csv';curr=rev/'tables/Table1_数据资格与研究分母.csv'
a,b=readcsv(orig),readcsv(curr)
diff=[(x['研究'],k) for x,y in zip(a,b) for k in x if x[k]!=y[k]]
ck('table1_only_two_description_fields_changed',len(a)==len(b)==7 and set(diff)==
   {('GSE297148','研究模型'),('GSE297148','界限')},diff)
other=[p.name for p in (old/'tables').iterdir() if p.is_file() and p.name!=orig.name and
       (not (rev/'tables'/p.name).is_file() or digest(p)!=digest(rev/'tables'/p.name))]
ck('all_other_copied_tables_identical',not other,other)

before=readcsv(old/'结论审查与修改表.csv');after=readcsv(rev/'结论审查与修改表.csv')
ck('historical_claim_review_preserved',len(before)==len(after)==53 and all(all(x[k]==y[k] for k in x)
   for x,y in zip(before,after)) and '8140/3' in next(x for x in after if x['结论编号']=='C007')['本次补充审查及决定'],
   'original 53 rows preserved, new clarification column added')
old_results=(old/'Results_审查修订稿.md').read_text(encoding='utf-8')
new_results=(rev/'Results_审查修订稿.md').read_text(encoding='utf-8')
def section(s,start,end):return s.split(start,1)[1].split(end,1)[0]
for start,end in [('## R2 ','## R3 '),('## R3 ','## R4 '),('## R4 ','## 本轮修改说明')]:
 ck('old_results_unchanged_'+start.strip(),section(old_results,start,end)==section(new_results,start,end),
    'no scientific results or denominators recalculated')
ck('R4_disagreements_hold_and_old_screening_preserved',all(s in new_results for s in ['0/24','0/9','54','64','8 项',
   '2 项','p100','−0.54','+3.82','HOLD']), 'including user-requested disagreements and HOLD')

old_plot=(task.parent/'cross_study_results_synthesis_20261116/scripts/plot_results.R').read_text(encoding='utf-8')
new_plot=(task/'scripts/relabel_figures.R').read_text(encoding='utf-8').split('\n# Additional PNG previews',1)[0]
normalized=new_plot.replace('PAAD297 PDO','PDAC297 PDO').replace('GSE297148 PAAD: nuclei','GSE297148 PDAC new: nuclei')
ck('plot_logic_only_label_changed',normalized.strip()==old_plot.strip(), 'same plot data, coordinates, HOLD and plotting logic')
figure_specs=[('Fig_R3_cycle_donors',(1725,1200)),('Fig_R4A_observed_donors',(1575,1350)),
              ('Fig_R4B_model_comparison',(1725,1350))]
figerrors=[]
for name,shape in figure_specs:
 pdf=rev/'figures'/f'{name}.pdf';png=rev/'figures'/f'{name}.png'
 if not pdf.exists() or pdf.read_bytes()[:4]!=b'%PDF':figerrors.append(name+':pdf')
 if not png.exists():figerrors.append(name+':png missing');continue
 h=png.read_bytes()[:24]
 if h[:8]!=b'\x89PNG\r\n\x1a\n' or struct.unpack('>II',h[16:24])!=shape:figerrors.append(name+':png dimensions')
ck('figure_files_and_dimensions',not figerrors,figerrors)
caption=(rev/'图表安排与图注.md').read_text(encoding='utf-8')
ck('main_figure_decision_and_precise_labels',all(s in caption for s in ['主文（研究者已决定）','PAAD297',
   '腺癌 NOS','H0','HS']) and '作者也可将其降至补充' not in caption, 'figure 2 remains in main text')

broken=[]
for f in [task/'README.md',task/'GSE297148许可与0110组织学查证报告.md']+list(rev.glob('*.md'))+list((rev/'sources').glob('*.md')):
 for target in re.findall(r'(?<!!)\[[^\]]+\]\(([^)]+)\)',f.read_text(encoding='utf-8')):
  if target.startswith(('http://','https://','#','mailto:')):continue
  t=unquote(target.split('#')[0])
  if t and not (f.parent/t).exists():broken.append(f'{f.relative_to(task)}: {target}')
ck('local_document_links_resolve',not broken,broken)
ck('no_fabricated_license_or_confirmation',all(s in (task/'GSE297148许可与0110组织学查证报告.md').read_text(encoding='utf-8')
   for s in ['不能保证','未找到','研究者复核','未下载']) and '工作稿' in new_results,
   'limits and pending human verification explicitly retained')

result={'utc':datetime.now(timezone.utc).isoformat(),'status':'PASS' if all(x['pass'] for x in checks) else 'FAIL',
        'n_checks':len(checks),'checks':checks,'scope':'static evidence, unchanged results, source links and graph presentation; not scientific validation',
        'human_author_review':'PENDING','data_rights':'platform policy and public metadata verified; third-party rights and final author confirmation pending',
        'scientific_release':'unchanged'}
(task/'checks/final_audit.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(result,ensure_ascii=False,indent=2))
if result['status']!='PASS':raise SystemExit(1)
