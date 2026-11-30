from common import *
from score_formulas import *
from scipy.stats import rankdata
import subprocess,gc
defs=json.loads((R/'assets/proposed_program_gene_sets.json').read_text());VERS=['common_raw4','common_raw4_remove_all11']
def rrun(script,args,folder):
 with (folder/(script+'_log.txt')).open('w',encoding='utf-8') as f:
  a=subprocess.run(['D:/Env/R-4.4.0/bin/Rscript.exe','--vanilla',script,*args],cwd=R,env=os.environ.copy(),stdout=f,stderr=subprocess.STDOUT)
 save(folder/(script+'_exit.json'),{'returncode':a.returncode,'utc':now()});return a.returncode
def programs(X,genes):
 gi={g:i for i,g in enumerate(genes)};total=np.asarray(X.sum(axis=0)).ravel();out={}
 for name,d in defs.items():
  for v in VERS:
   if not set(d[v]).issubset(gi):out[name+'__'+v]=np.full(X.shape[1],np.nan);continue
   a=X[[gi[g] for g in d[v]],:].toarray();out[name+'__'+v]=np.log1p(a*10000/total[None,:]).mean(axis=0)
 return out
def fixture(ds,folder):
 dest=R/'adaptation'/ds;dest.mkdir(exist_ok=True)
 X,genes,cells=read_bin(folder);idx=np.unique(np.linspace(0,len(cells)-1,12,dtype=int));XX=X[:,idx];cc=[cells[i] for i in idx];write_bin(dest,XX,genes,cc);del X;gc.collect()
 assert rrun('score_adapter.R',[dest.relative_to(R).as_posix(),'.','full'],dest)==0
 ec=rrun('author_adapter.R',[dest.relative_to(R).as_posix(),'.'],dest)
 if ec!=0:assert ec==3221225477 and 'AUTHOR_COMPLETE' in (dest/'author_adapter.R_log.txt').read_text(errors='replace') and (dest/'author_bcs.csv').exists()
 u=pd.read_csv(dest/'ucell.csv',index_col='cell').loc[cc];bc=bcs_formula(XX,genes);ar=pd.read_csv(dest/'author_bcs.csv',index_col='signature_id');gi={g:i for i,g in enumerate(genes)};ranks=np.minimum(rankdata(-XX.toarray(),axis=0,method='average'),1500);ue=be=pe=0
 for s in sigs:
  for arm in ['up','down']:
   ix=[gi[g] for g in s[arm] if g in gi];n=len(ix);sc=1-(ranks[ix,:].sum(axis=0)-n*(n+1)/2)/(n*1500-n*(n+1)/2);ue=max(ue,float(np.max(abs(sc-u[s['signature_id']+'__'+arm].to_numpy()))))
  v=bc[s['signature_id']]['bcs'];r=ar.loc[s['signature_id'],cc].to_numpy(float);assert np.array_equal(np.isfinite(v),np.isfinite(r));be=max(be,float(np.nanmax(abs(v-r))))
 ps=programs(XX,genes);dense=XX.toarray()
 for name,d in defs.items():
  for v in VERS:
   if not np.isfinite(ps[name+'__'+v]).all():continue
   ref=np.array([np.mean([np.log1p(dense[gi[g],i]*10000/dense[:,i].sum()) for g in d[v]]) for i in range(len(cc))]);pe=max(pe,float(np.max(abs(ref-ps[name+'__'+v]))))
 assert ue<1e-12 and be<.0051 and pe<1e-12
 assert classify(np.zeros(800))[1]['status']=='fewer_than4_distinct_scores';assert classify(np.arange(399))[1]['status']=='fewer_than400_finite_cells'
 save(dest/'checks.json',{'utc':now(),'status':'PASS_NUMERICAL_ONLY','UCell_max_abs_error':ue,'Beyondcell_max_abs_error':be,'program_max_abs_error':pe,'author_exit':ec,'author_shutdown_fault':ec!=0,'n_cells':len(cc),'n_signatures':len(sigs),'cell_positions':idx.tolist(),'scientific_validity_not_inferred':True});print('ADAPT',ds,ue,be,pe,flush=True)
def score(row):
 f=R/'units'/row['unit_id'];dest=R/'inputs'/row['unit_id'];dest.mkdir(exist_ok=True)
 if (f/'scored.json').exists():return
 assert (R/'adaptation'/row['dataset_id']/'checks.json').exists()
 X,genes,cells=read_bin(f);bc=bcs_formula(X,genes);pg=programs(X,genes);del X;gc.collect();assert rrun('score_adapter.R',[f.relative_to(R).as_posix(),'.','full'],f)==0
 u=pd.read_csv(f/'ucell.csv',index_col='cell').loc[cells];ann=pd.read_csv(f/'cell_technical.csv.gz');assert ann.cell_id.tolist()==cells
 data=ann.copy();data['D']=np.log1p(data.n_counts);data=pd.concat([data,pd.DataFrame(pg)],axis=1);records=[];group=[]
 for s in sigs:
  rec=pd.DataFrame({'cell_id':cells,'signature_id':s['signature_id'],**bc[s['signature_id']]});rec['ucell_signed']=np.where(rec.eligible,u[s['signature_id']+'__up'].to_numpy()-u[s['signature_id']+'__down'].to_numpy(),np.nan)
  for m in ['ucell_signed','bcs']:
   lab,z=classify(rec[m]);rec[m+'_label']=lab;group.append({'unit_id':row['unit_id'],'signature_id':s['signature_id'],'method':m,**z});data[s['signature_id']+'__'+m+'__score']=rec[m].to_numpy();data[s['signature_id']+'__'+m+'__label']=lab
  records.append(rec)
 pd.concat(records).to_csv(f/'scores_labels.csv.gz',index=False,compression='gzip');pd.DataFrame(group).to_csv(f/'group_summary.csv',index=False);data.to_csv(dest/'cells.csv.gz',index=False,compression='gzip')
 pd.DataFrame({'cell_id':cells,**pg}).to_csv(f/'program_scores.csv.gz',index=False,compression='gzip');save(f/'scored.json',{'utc':now(),'n_cells':len(cells),'protocol_sha256':sha(R/'protocol.json'),'input_sha256':sha(dest/'cells.csv.gz'),'label_sha256':sha(f/'scores_labels.csv.gz'),'program_sha256':sha(f/'program_scores.csv.gz')});print('SCORED',row['unit_id'],len(cells),flush=True)
if __name__=='__main__':
 import argparse
 pa=argparse.ArgumentParser();pa.add_argument('dataset',choices=['gbm','pdac']);args=pa.parse_args();units=pd.read_csv(R/'metadata'/(args.dataset+'_units.csv')).fillna('')
 cov=pd.read_csv(R/'metadata'/(args.dataset+'_coverage.csv'));assert cov[cov.kind.eq('drug_signature')].status.eq('eligible').all(),'signature coverage HOLD requires explicit per-signature handling'
 for ds,a in units.groupby('dataset_id'):
  fixture(ds,R/'units'/a.sort_values('unit_id').iloc[0].unit_id)
  for row in a.to_dict('records'):score(row)
  gc.collect()
