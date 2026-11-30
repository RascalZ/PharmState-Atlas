"""Read-only axes/metadata and coverage preflight, no score/state associations."""
from pathlib import Path
import sys,json,hashlib,collections,datetime
R=Path(__file__).resolve().parent;P=R.parents[2];B=P/'PharmState-Research'
sys.path[:0]=[str(B/'expression/GSE217956/.validation_deps'),str(B/'expression/GSE217956/.scipy_compat')]
import pandas as pd, numpy as np, anndata as ad
A=B/'eligibility/r1_input_completion_20261105';X=B/'exploration/pdac_predicted_sr_20261105'
def save(p,o):p.write_text(json.dumps(o,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for a in iter(lambda:f.read(8388608),b''):h.update(a)
 return h.hexdigest()
for d in ['metadata','assets','checks','logs','figures','tables','units','adaptation']:(R/d).mkdir(exist_ok=True)
release=json.loads((A/'input_release.json').read_text(encoding='utf-8'));sigs=json.loads((X/'assets/drug_signatures.json').read_text(encoding='utf-8'));progs=json.loads((X/'assets/state_programs.json').read_text(encoding='utf-8'))
axes={};summary=[];cov=[];signaturecov=[]
for d in release['datasets']:
 ds=d['dataset_id']
 if d['format']=='h5ad':
  p=Path(d['matrix']['path']);h=sha(p);assert h==d['matrix']['sha256']
  a=ad.read_h5ad(p,backed='r');obs=a.obs.copy();var=a.var.copy();genes=var[d['feature_symbol_column']].astype(str).tolist()
  meta={'dataset_id':ds,'shape':list(a.shape),'obs_columns':list(obs.columns),'var_columns':list(var.columns),'X_type':str(type(a.X)),'uns_keys':list(a.uns),'obs_preview':obs.head(2).astype(str).reset_index().to_dict('records'),'var_preview':var.head(2).astype(str).reset_index().to_dict('records'),'source_sha256':h,'path':str(p)}
  obs.to_csv(R/'metadata'/f'{ds}_obs.csv.gz',compression='gzip');var.to_csv(R/'metadata'/f'{ds}_var.csv')
  a.file.close()
 else:
  p=B/'scoring/signature_validation_20261105/inputs/pdac03/genes.txt';genes=p.read_text(encoding='utf-8').splitlines();meta={'dataset_id':ds,'shape':[46693,len(genes)],'axis_source':str(p),'source_sha256':sha(p)}
 counts=collections.Counter(genes);unique={g for g,n in counts.items() if n==1};axes[ds]=sorted(unique)
 meta['n_unique_symbols']=len(unique);meta['ambiguous_symbols']={g:n for g,n in counts.items() if n>1};summary.append(meta)
 for name,pr in progs.items():
  hit=sorted(set(pr)&unique);amb=sorted(set(pr)&{g for g,n in counts.items() if n>1})
  cov.append(dict(dataset_id=ds,program=name,n_original=len(pr),n_unique_exact=len(hit),ambiguous=';'.join(amb),missing=';'.join(sorted(set(pr)-unique)),genes=';'.join(hit)))
 for s in sigs:
  for arm in ['up','down']:
   hit=sorted(set(s[arm])&unique)
   signaturecov.append(dict(dataset_id=ds,drug=s['measured_drug'],signature_id=s['signature_id'],source=s['study'],primary=s['primary_for_drug'],arm=arm,n_original=len(s[arm]),n_unique_exact=len(hit),existing_min200_pass=len(hit)>=200,missing=';'.join(sorted(set(s[arm])-unique))))
rawds=[d['dataset_id'] for d in release['datasets'] if d['scale']=='raw_UMI'];common=set.intersection(*(set(axes[d]) for d in rawds));union=set(g for s in sigs for arm in ['up','down'] for g in s[arm]);defs={};cc=[]
for name,pr in progs.items():
 a=sorted(set(pr)&common);z=sorted(set(a)-union)
 defs[name]={'original':pr,'common_raw4':a,'common_raw4_remove_all11':z}
 cc.append({'program':name,'original':len(pr),'common_raw4':len(a),'common_raw4_remove_all11':len(z),'removed_input':len(a)-len(z),'common_fraction':len(a)/len(pr),'remaining_fraction_original':len(z)/len(pr)})
save(R/'metadata/axis_preflight.json',summary);save(R/'assets/unique_native_symbols.json',axes);save(R/'assets/proposed_program_gene_sets.json',defs);save(R/'checks/pre_association_coverage.json',{'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'raw_datasets':rawds,'state_associations_computed':False,'coverage':cc})
pd.DataFrame(cov).to_csv(R/'metadata/program_native_coverage.csv',index=False);pd.DataFrame(signaturecov).to_csv(R/'metadata/signature_native_coverage.csv',index=False)
print(json.dumps({'axes':[{k:v for k,v in m.items() if k not in ['obs_preview','var_preview']} for m in summary],'program_coverage':cc,'signature_minimum_by_dataset':pd.DataFrame(signaturecov).groupby('dataset_id').n_unique_exact.min().to_dict()},ensure_ascii=False,indent=2))
