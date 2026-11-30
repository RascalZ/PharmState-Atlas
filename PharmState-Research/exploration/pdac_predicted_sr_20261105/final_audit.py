from pathlib import Path
import sys,json,hashlib,datetime
R=Path(__file__).resolve().parent;P=R.parents[2];D=P/'PharmState-Research/expression/GSE217956';sys.path[:0]=[str(D/'.validation_deps'),str(D/'.scipy_compat')]
import numpy as np,pandas as pd
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
now=datetime.datetime.now(datetime.timezone.utc).isoformat();freeze=json.loads((R/'protocol_freeze.json').read_text(encoding='utf-8'))
for item in freeze['inputs']:assert digest(Path(item['path']))==item['sha256'],item['path']
old=P/'PharmState-Research/scoring/signature_validation_20261105';oldmanifest=json.loads((old/'delivery_manifest.json').read_text(encoding='utf-8'))
for item in oldmanifest['files']:assert digest(old/item['path'])==item['sha256'],item['path']
genehashes={digest(p) for p in (old/'inputs').glob('*/genes.txt')};assert len(genehashes)==1
audit=json.loads((R/'summaries/label_count_audit.json').read_text());assert len(audit)==12 and sum(a['n_cells'] for a in audit)==46693 and sum(a['label_rows'] for a in audit)==2147878
status=pd.read_csv(R/'summaries/DE_status.csv');assert len(status)==94 and not status.analysis_id.duplicated().any();tested=status[status.status.eq('TESTED_EXPLORATORY')];assert len(tested)==82
genes=0
for a in tested.itertuples():
 t=pd.read_csv(R/'DE_FDR'/(a.analysis_id+'.csv.gz'));assert t.gene.is_unique and len(t)==a.n_genes_tested;assert t.PValue.between(0,1).all() and t.pooled_family_FDR.between(0,1).all() and np.isfinite(t.logFC).all();genes+=len(t)
 if a.family=='primary_U25':assert a.n_pairs==12
paths=pd.read_csv(R/'summaries/all_pathways.csv.gz');assert len(paths.groupby(['analysis_id','mode']))==164;assert paths[paths['mode'].eq('remove_all11_inputs')].leading_edge_all11_input_count.eq(0).all()
for a in tested.itertuples():
 for mode in ['full','remove_all11_inputs']:
  coverage=pd.read_csv(R/'pathways'/(a.analysis_id+'__'+mode+'.csv.coverage.csv'));assert len(coverage)==50
  n=len(paths[paths.analysis_id.eq(a.analysis_id)&paths['mode'].eq(mode)]);assert n==coverage.reason.eq('tested').sum()
program=pd.read_csv(R/'summaries/patient_effect_statistics.csv');assert program.n_PDO.eq(12).all()
for p in (R/'figures').glob('*.png'):assert p.stat().st_size>1000 and p.read_bytes()[:8]==b'\x89PNG\r\n\x1a\n'
negative=[]
for p in (R/'DE').glob('*.negative_F_numerics.csv'):
 t=pd.read_csv(p);negative.append(dict(file=p.name,n=len(t),min_F=float(t.F.min())));assert (t.F>=-1e-4).all() and (t.PValue>=.999999).all()
skills=[('scanpy',P/'.agents/skills/scanpy/SKILL.md'),('statistical-analysis',P/'.agents/skills/statistical-analysis/SKILL.md'),('pathway-enrichment',P/'.agents/skills/pathway-enrichment/SKILL.md'),('scientific-visualization',P/'.agents/skills/scientific-visualization/SKILL.md'),('scientific-writing',P/'.agents/skills/scientific-writing/SKILL.md'),('ngs-bulk-rnaseq-differential-expression',Path('C:/Users/Hp/.codex/plugins/cache/openai-curated-remote/ngs-analysis/1.0.3/skills/ngs-bulk-rnaseq-differential-expression/SKILL.md'))]
record={'phase':'complete','completed_utc':now,'scope':'All12 PDAC relative predicted S/R exploration; earlier response-validation conclusion preserved','skills_actual':[{'name':n,'path':str(p),'sha256':digest(p)} for n,p in skills],'supervision':'This branch is not enrolled in supervision/registry.json; no self-enrollment, no cross-thread control, no Feishu send/edit. Complete local record only.','analysis_implementation':'Three disjoint R DE process shards; one foreground pathway process, fgsea nproc=1; deterministic seeds; no sub-agents, retraining, transfer or dependency upgrades.','annotation_implementation':'scanpy skill contracts only; no Scanpy pipeline executed; custom sparse-count annotation.','draft_status':'Agent-checked local evidence; accountable human verification pending. No submission approval claimed.'}
(R/'activity_record.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
acc={'status':'PASS_FOR_EXPLORATORY_DELIVERY_ONLY','completed_utc':now,'n_PDO':12,'n_cells':46693,'label_rows':2147878,'n_DE_models_tested':82,'n_not_tested_insufficient_pairs':12,'n_gene_tests_all_families':genes,'n_pathway_runs':164,'n_pathway_tests':len(paths),'n_pathway_unestimable_pvalues':int(paths.pval.isna().sum()),'frozen_inputs_unchanged':True,'legacy_manifest_files_verified_unchanged':len(oldmanifest['files']),'gene_axes_identical_all12':True,'strict_label_and_raw_UMI_sum_audit':True,'primary_paired_design_QC':'qc/preflight.json and qc/visual_review.json','negative_F_boundary_handling':negative,'scientific_scope':'Expression-associated relative predicted groups only; no validated efficacy or causal claim; old release and response-validation conclusion not changed.','not_started':['GBM','five_dataset_full_analysis','transfer','retraining','production_import'],'human_manuscript_verification':'pending'}
(R/'acceptance.json').write_text(json.dumps(acc,ensure_ascii=False,indent=2),encoding='utf-8')
files=[dict(path=str(p.relative_to(R)).replace('\\','/'),bytes=p.stat().st_size,sha256=digest(p)) for p in sorted(R.rglob('*')) if p.is_file() and p.name!='delivery_manifest.json' and '__pycache__' not in p.parts]
(R/'delivery_manifest.json').write_text(json.dumps({'created_utc':now,'files':files,'scope':'New task outputs only; original raw inputs referenced and hash-verified in old task.'},ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'status':acc['status'],'files':len(files),'gene_tests':genes,'pathway_tests':len(paths),'old_files_unchanged':len(oldmanifest['files'])}),flush=True)
