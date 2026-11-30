"""Frozen technical adapters only; no state scores or associations are computed here."""
from pathlib import Path
import sys,os,json,hashlib,datetime,time,gc,subprocess,collections,argparse
R=Path(__file__).resolve().parent;P=R.parents[2];B=P/'PharmState-Research'
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
sys.path[:0]=[str(B/'expression/GSE217956/.validation_deps'),str(B/'expression/GSE217956/.scipy_compat')]
import pandas as pd,numpy as np,h5py,anndata as ad
from scipy import sparse
from scipy.stats import rankdata
cfg=json.loads((R/'protocol.json').read_text(encoding='utf-8'));sigs=json.loads((R/'assets/drug_signatures.json').read_text(encoding='utf-8'))
axes={x['dataset_id']:x for x in json.loads((R/'metadata/axis_preflight.json').read_text(encoding='utf-8'))}
plans=pd.read_csv(R/'metadata/unit_plan.csv').fillna('')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8388608),b''):h.update(b)
 return h.hexdigest()
def save(p,o):Path(p).write_text(json.dumps(o,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
protocol_hash=sha(R/'protocol.json');assert protocol_hash==json.loads((R/'checks/protocol_freeze.json').read_text())['protocol_sha256']
def check_budget():
 f=R/'checks/runtime_start.json'
 if not f.exists():save(f,{'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'epoch':time.time(),'budget_hours':3})
 budget=json.loads((R/'resource_decision.json').read_text(encoding='utf-8'))['wall_budget_hours'] if (R/'resource_decision.json').exists() else 3
 if time.time()-json.loads(f.read_text())['epoch']>budget*3600:raise RuntimeError('RESOURCE_BUDGET_HOLD')
def write_bin(dest,X,genes,cells):
 dest.mkdir(exist_ok=True,parents=True);X=X.tocsc();X.sort_indices();X.eliminate_zeros()
 assert X.shape==(len(genes),len(cells)) and len(set(genes))==len(genes) and len(set(cells))==len(cells)
 assert np.all(np.isfinite(X.data)) and np.all(X.data>=0) and np.all(X.data==np.floor(X.data))
 X.data.astype('<f8').tofile(dest/'x.bin');X.indices.astype('<i4').tofile(dest/'i.bin');X.indptr.astype('<i4').tofile(dest/'p.bin')
 (dest/'genes.txt').write_text('\n'.join(genes)+'\n',encoding='utf-8');(dest/'cells.txt').write_text('\n'.join(cells)+'\n',encoding='utf-8')
 save(dest/'matrix.json',{'nnz':int(X.nnz),'total_UMI':int(X.sum()),'shape':list(X.shape)})
def prepare(row):
 ds=row['dataset_id'];f=R/'units'/row['unit_id'];f.mkdir(exist_ok=True)
 if (f/'prepared.json').exists():return f
 info=axes[ds];a=ad.read_h5ad(info['path'],backed='r');obs=a.obs.copy();var=a.var.copy();positions=np.flatnonzero(obs.group_id.astype(str).to_numpy()==row['group_id']);ob=obs.iloc[positions].copy();assert len(ob)==row['n_cells']
 assert ob.donor_id.astype(str).str.replace(ds+'::','',regex=False).eq(row['donor_id'].replace(ds+'::','')).all(),'donor axis mismatch'
 col=next(d['feature_symbol_column'] for d in json.loads((B/'eligibility/r1_input_completion_20261105/input_release.json').read_text(encoding='utf-8'))['datasets'] if d['dataset_id']==ds)
 symbols=var[col].astype(str).tolist();freq=collections.Counter(symbols);genes=[g if freq[g]==1 else '__AMBIGUOUS_NATIVE_ROW_'+str(i) for i,g in enumerate(symbols)];cells=ob.cell_id.astype(str).tolist()
 if isinstance(a.X,ad.abc.CSRDataset):
  aa=a.file['X'];ptr=aa['indptr'][:];vs=[];ii=[];jj=[]
  for start in range(0,len(positions),256):
   pos=positions[start:start+256];left,right=int(ptr[pos[0]]),int(ptr[pos[-1]+1]);ix=aa['indices'][left:right];v=aa['data'][left:right]
   source_rows=np.repeat(np.arange(pos[0],pos[-1]+1),np.diff(ptr[pos[0]:pos[-1]+2]));lookup={int(p):k+start for k,p in enumerate(pos)}
   keep=np.isin(source_rows,pos);vs.append(v[keep]);ii.append(ix[keep]);jj.append(np.array([lookup[int(k)] for k in source_rows[keep]],dtype=np.int32))
  X=sparse.coo_matrix((np.concatenate(vs),(np.concatenate(ii),np.concatenate(jj))),shape=(a.n_vars,len(positions))).tocsc();del vs,ii,jj
 else:
  # Stream CSC gene columns, retaining only requested cells: do not load full study.
  aa=a.file['X'];ptr=aa['indptr'][:];lookup=np.full(a.n_obs,-1,dtype=np.int32);lookup[positions]=np.arange(len(positions));vs=[];ii=[];jj=[]
  for j in range(0,a.n_vars,256):
   end=min(j+256,a.n_vars);left,right=int(ptr[j]),int(ptr[end]);ix=aa['indices'][left:right];v=aa['data'][left:right];new=lookup[ix];keep=new>=0
   vs.append(v[keep]);jj.append(new[keep]);ii.append(np.repeat(np.arange(j,end,dtype=np.int32),np.diff(ptr[j:end+1]))[keep])
  X=sparse.coo_matrix((np.concatenate(vs),(np.concatenate(ii),np.concatenate(jj))),shape=(a.n_vars,len(positions))).tocsc();del vs,ii,jj
 a.file.close();write_bin(f,X,genes,cells)
 ob.to_csv(f/'source_obs.csv.gz',index=False,compression='gzip')
 pd.DataFrame({'native_row':np.arange(len(genes)),'native_symbol':symbols,'scoring_axis':genes,'unique_exact': [freq[g]==1 for g in symbols]}).to_csv(f/'feature_mapping.csv.gz',index=False,compression='gzip')
 totals=np.asarray(X.sum(axis=0)).ravel();det=np.diff(X.indptr)
 assert np.all(totals>0)
 ann=pd.DataFrame({'cell_id':cells,'unit_id':row['unit_id'],'donor_id':row['donor_id'],'n_counts':totals,'n_genes':det})
 if ds=='GSE173278':
  auth=pd.read_csv(P/'NEW/data/confirmed/GSE173278/source/GSE173278_scRNAseq_filtered_cells_metadata.csv.gz');assert not auth.cell_name.duplicated().any()
  auth=auth.set_index('cell_name');ann['author_cell_type']=auth.cell_type.reindex(cells).fillna('unavailable_in_filtered_author_metadata').to_numpy()
 elif ds=='GSE202263':ann['author_cell_type']=ob.author_cell_type.to_numpy()
 else:ann['author_cell_type']='not_available_in_accepted_cell_map'
 ann.to_csv(f/'cell_technical.csv.gz',index=False,compression='gzip')
 save(f/'prepared.json',{'protocol_sha256':protocol_hash,'unit':row,'source_path':info['path'],'source_sha256':info['source_sha256'],'count_total':int(totals.sum()),'n_cells':len(cells),'n_genes':len(genes),'ambiguous_symbols_excluded_from_sets_not_background':{k:v for k,v in freq.items() if v>1},'prepared_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
 return f
def read_bin(f):
 genes=(f/'genes.txt').read_text(encoding='utf-8').splitlines();cells=(f/'cells.txt').read_text(encoding='utf-8').splitlines();m=json.loads((f/'matrix.json').read_text())
 X=sparse.csc_matrix((np.fromfile(f/'x.bin','<f8'),np.fromfile(f/'i.bin','<i4'),np.fromfile(f/'p.bin','<i4')),shape=(len(genes),len(cells)))
 return X,genes,cells
def bcs_formula(X,genes):
 gi={g:i for i,g in enumerate(genes)};total=np.asarray(X.sum(axis=0)).ravel();out={}
 for s in sigs:
  arms={};det={}
  for arm in ['up','down']:
   ix=[gi[g] for g in s[arm] if g in gi];assert len(ix)>=200
   y=X[ix,:].toarray();det[arm]=(y>0).sum(axis=0);y=np.log1p(y*(10000/total)[None,:]);sm=y.sum(axis=0);avg=y.mean(axis=0);sd=y.std(axis=0,ddof=1)
   with np.errstate(divide='ignore',invalid='ignore'):arms[arm]=avg*(sm-sd)/(avg+sd)
  both=np.isnan(arms['up'])&np.isnan(arms['down']);score=np.round(np.nan_to_num(arms['up'],nan=0)-np.nan_to_num(arms['down'],nan=0),2);eligible=det['up']+det['down']>=50;score[both|~eligible]=np.nan
  out[s['signature_id']]={'bcs':score,'eligible':eligible,'detected_up':det['up'],'detected_down':det['down']}
 return out
def rscore(f,mode):
 with (f/'R_execution.log').open('w',encoding='utf-8') as log:
  done=subprocess.run(['D:/Env/R-4.4.0/bin/Rscript.exe','score_adapter.R',f.relative_to(R).as_posix(),'.','full'],cwd=R,stdout=log,stderr=subprocess.STDOUT,env=os.environ.copy())
 save(f/'process_exit.json',{'returncode':done.returncode,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
 if done.returncode:raise RuntimeError('R adapter failed: '+str(f)+' returncode='+str(done.returncode))
 if mode=='fixture':
  with (f/'author_execution.log').open('w',encoding='utf-8') as log:
   bcenv=os.environ.copy();bcenv.update(LC_ALL='C',LANG='C')
   bc=subprocess.run(['D:/Env/R-4.4.0/bin/Rscript.exe','--vanilla','author_adapter.R',f.relative_to(R).as_posix(),'.'],cwd=R,stdout=log,stderr=subprocess.STDOUT,env=bcenv)
  save(f/'author_process_exit.json',{'returncode':bc.returncode})
  # Do NOT equate a complete written calculation with a clean process exit.
  # Known Seurat-only shutdown fault is recorded separately; numerical acceptance
  # still requires complete cell/signature axes, identical NA masks and values below.
  if bc.returncode:
   marker=(f/'author_execution.log').read_text(encoding='utf-8',errors='replace')
   assert bc.returncode==3221225477 and 'AUTHOR_COMPLETE' in marker and (f/'author_bcs.csv').exists(),'author computation failed before complete output'
def classify(v):
 a=np.asarray(v,float);finite=np.isfinite(a);x=a[finite];lab=np.full(len(a),'not_scored',object);why='';lo=hi=np.nan
 if len(x)<400:why='fewer_than400_finite_cells'
 elif len(np.unique(x))<4:why='fewer_than4_distinct_scores'
 else:
  lo,hi=np.quantile(x,[.25,.75],method='linear')
  if lo>=hi:why='collapsed_quantile_boundaries'
  elif min(np.sum(x<lo),np.sum(x>hi))<100:why='fewer_than100_cells_in_either_strict_tail'
 if why:lab[finite]='unclassifiable'
 else:
  lab[finite]='middle';lab[finite&((a==lo)|(a==hi))]='boundary_tie';lab[finite&(a<lo)]='pred_R';lab[finite&(a>hi)]='pred_S'
 return lab,{'n_finite':int(finite.sum()),'n_R':int((lab=='pred_R').sum()),'n_S':int((lab=='pred_S').sum()),'n_boundary':int((lab=='boundary_tie').sum()),'n_zero':int(np.sum(x==0)),'n_distinct':len(np.unique(x)),'q_low':float(lo),'q_high':float(hi),'status':why or 'groupable'}
def adapt(row):
 check_budget();f=prepare(row);dest=R/'adaptation'/row['dataset_id'];dest.mkdir(exist_ok=True)
 if (dest/'checks.json').exists():return
 X,genes,cells=read_bin(f);idx=np.unique(np.linspace(0,len(cells)-1,12,dtype=int));X=X[:,idx];cells=[cells[i] for i in idx];write_bin(dest,X,genes,cells);rscore(dest,'fixture')
 u=pd.read_csv(dest/'ucell.csv',index_col='cell').loc[cells];gi={g:i for i,g in enumerate(genes)};ranks=np.minimum(rankdata(-X.toarray(),axis=0,method='average'),1500);maxerr=0
 for s in sigs:
  for arm in ['up','down']:
   ix=[gi[g] for g in s[arm] if g in gi];n=len(ix);score=1-(ranks[ix,:].sum(axis=0)-n*(n+1)/2)/(n*1500-n*(n+1)/2)
   maxerr=max(maxerr,float(np.max(np.abs(score-u[s['signature_id']+'__'+arm].to_numpy()))))
 assert maxerr<1e-12
 py=bcs_formula(X,genes);author=pd.read_csv(dest/'author_bcs.csv',index_col='signature_id');maxb=0
 for s in sigs:
  v=py[s['signature_id']]['bcs'];r=author.loc[s['signature_id'],cells].to_numpy(float);assert np.array_equal(np.isfinite(v),np.isfinite(r))
  if np.isfinite(v).any():maxb=max(maxb,float(np.nanmax(np.abs(v-r))))
 assert maxb<.0051
 assert classify(np.zeros(800))[1]['status']=='fewer_than4_distinct_scores'
 assert classify(np.arange(399))[1]['status']=='fewer_than400_finite_cells'
 lab,z=classify(np.repeat(np.arange(8),100));assert not np.any((np.repeat(np.arange(8),100)==z['q_low'])&(lab=='pred_R'))
 # Synthetic signature-empty and single-arm cells test NA arithmetic without changing real fixtures.
 union=set(g for s in sigs for arm in ['up','down'] for g in s[arm]);background=next(g for g in genes if g not in union);guard=np.zeros((len(genes),2));guard[gi[background],:]=100
 arm=[gi[g] for g in sigs[0]['up'] if g in gi][:60];guard[arm,1]=1;guard_out=bcs_formula(sparse.csc_matrix(guard),genes)
 assert all(np.isnan(z['bcs'][0]) for z in guard_out.values());assert np.isfinite(guard_out[sigs[0]['signature_id']]['bcs'][1])
 checks={'status':'PASS_NUMERICAL_SCORE_CHECKS_WITH_AUTHOR_SHUTDOWN_FAULT','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'unit':row['unit_id'],'fixture_cell_positions':idx.tolist(),'n_cells':len(cells),'n_signature_arms':22,'ucell_max_abs_error':maxerr,'author_bcs_max_abs_error':maxb,'all_missing_and_eligibility_mask_equal':True,'signature_empty_and_single_arm_guard':True,'grouping_boundary_degenerate_small_n_checks':True,'program_check':'separate program_adapter_check required before associations','author_process_exit':json.loads((dest/'author_process_exit.json').read_text()),'shutdown_fault_does_not_count_as_clean_script_success':True,'protocol_sha256':protocol_hash}
 save(dest/'checks.json',checks);print('ADAPT_PASS',row['dataset_id'],maxerr,maxb,flush=True)
def score(row):
 check_budget();f=prepare(row)
 if (f/'scored.json').exists():print('REUSE_SCORE',row['unit_id'],flush=True);return
 assert (R/'adaptation'/row['dataset_id']/'checks.json').exists()
 start=time.monotonic();X,genes,cells=read_bin(f);bc=bcs_formula(X,genes);del X;gc.collect();rscore(f,'full')
 u=pd.read_csv(f/'ucell.csv',index_col='cell').loc[cells];records=[];group=[]
 for s in sigs:
  rec=pd.DataFrame({'cell_id':cells,'signature_id':s['signature_id'],'drug':s['measured_drug'],'source':s['study'],'primary_signature':s['primary_for_drug'],**bc[s['signature_id']]})
  rec['ucell_signed']=np.where(rec.eligible,u[s['signature_id']+'__up'].to_numpy()-u[s['signature_id']+'__down'].to_numpy(),np.nan)
  for m in ['ucell_signed','bcs']:
   rec[m+'_label'],summary=classify(rec[m]);group.append({'unit_id':row['unit_id'],'signature_id':s['signature_id'],'method':m,**summary})
  records.append(rec)
 pd.concat(records).to_csv(f/'scores_labels.csv.gz',index=False,compression='gzip');pd.DataFrame(group).to_csv(f/'group_summary.csv',index=False)
 save(f/'scored.json',{'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'protocol_sha256':protocol_hash,'score_sha256':sha(f/'scores_labels.csv.gz'),'seconds':time.monotonic()-start,'n_cells':len(cells),'n_signatures':len(sigs),'drug_efficacy_validation':False})
 print('SCORED',row['unit_id'],len(cells),round(time.monotonic()-start,1),'sec',flush=True)
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['adapt','score']);a=parser.parse_args()
 for ds in ['GSE173278','GSE141946','GSE202263']:
  selected=plans[(plans.dataset_id==ds)&plans.attempt_scoring.astype(bool)].sort_values('group_id')
  if a.mode=='adapt':adapt(selected[selected.unit_id==cfg['adaptation']['units'][ds]].iloc[0].to_dict())
  else:
   for row in selected.to_dict('records'):score(row)
  gc.collect()
