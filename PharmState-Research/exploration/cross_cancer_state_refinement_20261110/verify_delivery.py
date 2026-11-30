"""Final bounded delivery audit. No new model fits, statistical tests or analysis branches."""
from common import *
import re,subprocess,collections,struct
cfg=frozen();checks={}
files=[v for v in cfg.values() if isinstance(v,list) and v and isinstance(v[0],dict) and 'relative_path' in v[0]][0]
for x in files:assert sha(R/x['relative_path'])==x['sha256'],x['relative_path']
for x in pd.read_csv(R/'输入与来源清单.csv').itertuples():assert sha(x.path)==x.sha256,x.path
for x in json.loads((R/'metadata/evidence_locations.json').read_text(encoding='utf-8')):assert sha(x['local_path'])==x['sha256'],x['evidence_id']
checks['frozen_source_and_evidence_hashes']=True
E=pd.read_csv(R/'tables/evidence.csv');O=pd.read_csv(R/'tables/prior_overview.csv');Q=pd.read_csv(R/'额外状态候选判定.csv');A=pd.read_csv(R/'tables/paired_summaries.csv');S=pd.read_csv(R/'tables/support_preflight.csv')
def pick(ds,sig,pr,model='M2',method='ucell_signed',co='all',v=VERSIONS[0]):
 a=E[(E.dataset_id==ds)&(E.signature_id==sig)&(E.program==pr)&(E.model==model)&(E.method==method)&(E.cohort==co)&(E.version==v)];assert len(a)==1;return a.iloc[0]
assert len(Q)==9 and (Q.classification=='HOLD_not_qualified').all()
# Text assertions: check original direction denominators and current cycle, extra-state and support claims.
for ds,n in zip(STUDIES,[12,7,3,3]):
 for sig in SIGS:
  for method in METHODS:
   z=O[(O.dataset_id==ds)&(O.signature_id==sig)&(O.program=='cycle_program')&(O.method==method)].iloc[0]
   assert z.n_eligible_donors==n and z.same_as_mean_direction==n
   assert np.sign(z.mean_S_minus_R)==(-1 if sig=='sig-21304' else 1)
for ds,ns in [(STUDIES[0],[12,12,12]),(STUDIES[1],[7,7,6])]:
 for sig,n in zip(SIGS,ns):
  z=pick(ds,sig,PROGRAMS[0],'M1');assert z.n_eligible_donors==n and z.direction_support==n
for pr in PROGRAMS[1:]:
 z=pick(STUDIES[0],'sig-21426',pr);assert (z.n_eligible_donors,z.n_eligible_units,z.n_S,z.n_R,z.direction_support)==(11,11,5661,3412,11);assert abs(z.q-.01171875)<1e-12
 assert pick(STUDIES[1],'sig-21426',pr).n_eligible_donors==4 and pick(STUDIES[1],'sig-21426',pr,method='bcs').n_eligible_donors==3
 assert pick(STUDIES[0],'sig-21426',pr,v=VERSIONS[1]).n_eligible_donors==11
 assert pick(STUDIES[0],'sig-21426',pr,method='bcs').mean_effect<0
 assert abs(pick(STUDIES[0],'sig-20898',pr,method='bcs').q-.046875)<1e-12
 for ds in STUDIES:
  for m in METHODS:assert pick(ds,'sig-21304',pr,method=m).n_eligible_donors==0
s=S[(S.dataset_id==STUDIES[0])&(S.signature_id=='sig-21304')&(S.cohort=='all')&(S.version==VERSIONS[0])&(S.program==PROGRAMS[1])&(S.base_model=='M2')]
assert s[s.method=='ucell_signed'].reason.str.contains('C_empty').sum()==11
assert s[s.method=='bcs'].reason.str.contains('C_empty').sum()==12
checks['reported_effects_denominators_and_support_assertions']=True
# Exact old statistics stay fixed despite the new restricted families.
orig=pd.read_csv(OLD/'跨研究_药物_状态_证据表.csv');orig=orig[orig.is_main&orig.primary_signature&orig.version.eq(VERSIONS[0])]
k=['dataset_id','stratum','signature_id','method','program','version'];m=O.merge(orig,on=k,validate='one_to_one',suffixes=('_copy','_source'));assert len(m)==240
for col in ['mean_S_minus_R','n_eligible_donors','CI95_low','CI95_high','exact_sign_flip_p','new_family_BH_q']:
 a=m[col+'_copy'].to_numpy();b=m[col+'_source'].to_numpy();assert np.array_equal(np.isfinite(a),np.isfinite(b));assert np.allclose(a,b,atol=1e-14,rtol=0,equal_nan=True)
checks['old_240_rows_statistics_unchanged']=True
# Annotated deliverables must retain every computed value unchanged.
for human,raw,col in [('完整条件关联证据表.csv','tables/evidence.csv','mean_effect'),('逐单位模型效应.csv','tables/unit_effects.csv','effect'),('逐供者效应.csv','tables/donor_effects.csv','effect')]:
 a=pd.read_csv(R/human);b=pd.read_csv(R/raw);assert len(a)==len(b);assert np.allclose(a[col],b[col],equal_nan=True,atol=1e-14,rtol=0)
checks['human_tables_match_raw_estimates']=True
claims=pd.read_csv(R/'claims.csv');text=(R/'结论与下一步.md').read_text(encoding='utf-8');found={}
for i,line in enumerate(text.splitlines(),1):
 ids=re.findall(r'\[claim:(C\d+)\]',line)
 if ids:
  assert len(ids)==1 and ids[0] not in found
  clean=re.sub(r'\[(?:claim|evidence):[^\]]+\]','',line);h=hashlib.sha256(' '.join(clean.split()).encode()).hexdigest();row=claims[claims.claim_id==ids[0]];assert len(row)==1 and row.claim_text_sha256.iloc[0]==h,ids[0];found[ids[0]]=i
assert len(found)==len(claims)==44;checks['claim_hashes_and_unique_lines']=len(found)
required=['README.md','方案.md','protocol.json','首轮观察整理.md','既有六药四状态总览.csv','条件比较资格与支持表.csv','逐单位模型效应.csv','逐供者效应.csv','完整条件关联证据表.csv','组成敏感性.csv','去输入敏感性.csv','供者留一汇总.csv','额外状态候选判定.csv','结论与下一步.md','结论—证据对应表.csv','图表说明与图注.md','实际技能记录.md','核对记录.md','输入与来源清单.csv','复跑命令.md']
for f in required:assert (R/f).is_file() and (R/f).stat().st_size>0,f
for f in (R/'figures').glob('*.png'):
 b=f.read_bytes();assert b[:8]==b'\x89PNG\r\n\x1a\n';w,h=struct.unpack('>II',b[16:24]);assert w>=3000 and h>=1400;pos=8;dpi=None
 while pos<len(b):
  n=struct.unpack('>I',b[pos:pos+4])[0];typ=b[pos+4:pos+8]
  if typ==b'pHYs':
   xx,yy,unit=struct.unpack('>IIB',b[pos+8:pos+17]);dpi=min(xx,yy)*.0254 if unit==1 else None
  pos+=n+12
 assert dpi is not None and dpi>=299
checks['required_deliverables_present']=len(required);checks['PNG_300dpi_checked']=len(list((R/'figures').glob('*.png')))
scripts=P/'.agents/skills/scientific-writing/scripts'
commands=[('source_structure',['validate_manifest.py','source_manifest.json','--kind','source']),('consistency',['check_consistency.py','consistency_manifest.json']),('references',['check_references.py','source_manifest.json']),('draft_claim_gate',['audit_claims.py','结论与下一步.md','claims.csv','source_manifest.json']),('human_verified_source_gate',['validate_manifest.py','source_manifest.json','--kind','source','--require-verified'])]
cli=[]
for name,args in commands:
 cp=subprocess.run([sys.executable,'-X','utf8',str(scripts/args[0]),*args[1:]],cwd=R,capture_output=True,text=True,encoding='utf-8');rec={'name':name,'args':args,'returncode':cp.returncode,'stdout':cp.stdout,'stderr':cp.stderr};cli.append(rec)
save(R/'checks/writing_cli_checks.json',cli)
for x in cli:print(x['name'],x['returncode'],x['stdout'][:250],x['stderr'][:250])
# Expected human gates are reported separately; scientific calculations do not require invented human signoff.
for x in cli[:3]:assert x['returncode']==0,x['name']
for x in cli[3:]:
 data=json.loads(x['stdout']);codes={i['code'] for i in data['issues'] if i['severity']=='error'};allowed={'CLAIM_NOT_VERIFIED','UNVERIFIED_CLAIM_EVIDENCE','SOURCE_NOT_VERIFIED','UNVERIFIED_CITATION_MARKER'}
 assert codes<=allowed,(x['name'],codes)
checks['writing_structure_consistency_references']='PASS';checks['human_verification_gate']='not passed; no human verification claimed; expected draft status'
checks['visual_review']='all six PNG viewed; corrected labels and clipping; no scientific values changed'
checks['analysis_completed']=True;checks['scientific_extra_candidates']='0/9 qualified; HOLD due evidence/support/denominators';checks['original_candidates']='0/24 unchanged';checks['no_automatic_next_stage']=True
checks['utc']=now();checks['elapsed_hours']=(time.time()-json.loads((R/'checks/task_start.json').read_text())['epoch'])/3600;checks['task_bytes_before_final_manifest']=sum(p.stat().st_size for p in R.rglob('*') if p.is_file());assert checks['elapsed_hours']<10;assert checks['task_bytes_before_final_manifest']<4*1024**3
save(R/'checks/final_acceptance.json',checks)
log('bounded_task_complete',primary_skill='statistical-analysis',report_skill='scientific-writing',outputs='complete evidence tables, three figure groups, support supplement, review report and evidence registry',acceptance='implementation and delivery PASS; 0/9 extra-state qualified; original 0/24 unchanged',next_stage='STOP; no automatic new analysis')
manifest=[]
for p in sorted(R.rglob('*')):
 if p.is_file() and p.name!='final_manifest.csv' and '__pycache__' not in p.parts:manifest.append({'relative_path':str(p.relative_to(R)),'bytes':p.stat().st_size,'sha256':sha(p)})
pd.DataFrame(manifest).to_csv(R/'final_manifest.csv',index=False,encoding='utf-8-sig')
print('FINAL_ACCEPTANCE',json.dumps(checks,ensure_ascii=False))
