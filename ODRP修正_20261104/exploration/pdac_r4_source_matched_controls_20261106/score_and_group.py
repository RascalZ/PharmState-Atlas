from common import *
import subprocess,os,time,gc
from scipy.stats import spearmanr
cfg=json.loads((R/'protocol.json').read_text(encoding='utf-8'));assert sha(R/'protocol.json')==json.loads((R/'protocol_freeze.json').read_text())['sha256']
sig=json.loads((R/'assets/control_signatures.json').read_text(encoding='utf-8'));meta=pd.read_csv(R/'assets/PDO_metadata.csv');genes=(R/'assets/genes.txt').read_text().splitlines();gi={g:i for i,g in enumerate(genes)}
catalog=pd.read_csv(R/'contrast_catalog.csv');NS=len(sig);NG=len(genes)
def classify(a):
 finite=np.isfinite(a);v=a[finite];labels=np.zeros(len(a),np.int8);reason='groupable';lo=hi=np.nan
 if len(v)<400:reason='fewer_than400_finite_cells'
 elif len(np.unique(v))<4:reason='fewer_than4_distinct_scores'
 else:
  lo,hi=np.quantile(v,[.25,.75],method='linear')
  if lo>=hi:reason='collapsed_boundaries'
  elif min((v<lo).sum(),(v>hi).sum())<100:reason='fewer_than100_each_tail'
 if reason!='groupable':labels[finite]=5
 else:
  labels[finite]=1;labels[finite&((a==lo)|(a==hi))]=2;labels[finite&(a<lo)]=3;labels[finite&(a>hi)]=4
 return labels,dict(status=reason,n_finite=int(len(v)),eligible_fraction=float(finite.mean()),q_low=lo,q_high=hi,n_R=int((labels==3).sum()),n_S=int((labels==4).sum()),n_boundary=int((labels==2).sum()))
def jacc(a,b):
 den=np.sum(a|b);return float(np.sum(a&b)/den) if den else np.nan
if not (R/'execution_start.json').exists():jsave(R/'execution_start.json',{'utc':now(),'epoch':time.time(),'budget_hours':4})
event('full_matched_score_group_pipeline','started',['statistical-analysis','pathway-enrichment'],['protocol.json','assets/control_signatures.json','input_manifest.json'],['scores/','pseudobulk/'],'Official UCell ranking with algebraically identical matrix sum and official validation; unchanged BCS formula and strict PDO tails. No outcome-driven adjustment.')
for pidx,m in enumerate(meta.itertuples()):
 sid=m.source_id;done=R/'scores'/(sid+'.complete.json')
 if done.exists():print('REUSE',sid,flush=True);continue
 t=time.monotonic();env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
 with (R/'logs'/(sid+'.ucell.log')).open('w',encoding='utf-8') as log:
  result=subprocess.run(['D:/Env/R-4.4.0/bin/Rscript.exe',str(R/'score_ucell_cached.R'),sid],cwd=R,stdout=log,stderr=subprocess.STDOUT,env=env)
 assert result.returncode==0,('UCell failed',sid)
 arms_u=np.fromfile(R/'cache'/(sid+'.ucell_arms.bin'),'<f8').reshape(m.n_cells,NS*2).T
 X,gg,cells=readX(sid);assert gg==genes;totals=np.asarray(X.sum(axis=0)).ravel()
 Y=X.copy();Y.data=np.log1p(Y.data*np.repeat(10000/totals,np.diff(Y.indptr)));Y2=Y.multiply(Y);D=X.copy();D.data=np.ones_like(D.data)
 B=np.empty((NS*2,len(cells)));det=np.empty((NS*2,len(cells)),np.int16)
 for first in range(0,NS*2,64):
  last=min(first+64,NS*2);indices=[np.array([gi[g] for g in sig[k//2]['up' if k%2==0 else 'down']]) for k in range(first,last)];sz=np.array([len(i) for i in indices]);W=sparse.csr_matrix((np.ones(sum(sz)),(np.repeat(np.arange(len(indices)),sz),np.concatenate(indices))),shape=(len(indices),NG))
  sm=(W@Y).toarray();sq=(W@Y2).toarray();avg=sm/sz[:,None];sd=np.sqrt(np.maximum((sq-sm**2/sz[:,None])/(sz[:,None]-1),0))
  with np.errstate(divide='ignore',invalid='ignore'):B[first:last]=avg*(sm-sd)/(avg+sd)
  det[first:last]=(W@D).toarray().astype(np.int16)
 eligible=(det[::2]+det[1::2])>=50;u=arms_u[::2]-arms_u[1::2];both=np.isnan(B[::2])&np.isnan(B[1::2]);b=np.round(np.nan_to_num(B[::2],nan=0)-np.nan_to_num(B[1::2],nan=0),2);b[both|~eligible]=np.nan;u[~eligible]=np.nan
 del Y,Y2,D,B,det,arms_u;gc.collect()
 old=pd.read_csv(SCO/'inputs'/sid/'cell_scores.csv.gz');checks=[]
 for i in range(2):
  z=old[old.signature_id.eq(sig[i]['signature_id'])].set_index('cell').loc[cells]
  for method,value in [('ucell_signed',u[i]),('bcs',b[i])]:
   error=float(np.nanmax(np.abs(z[method].to_numpy()-value)));same_missing=np.array_equal(np.isnan(value),z[method].isna());labels_same=np.array_equal(classify(value)[0],classify(z[method].to_numpy())[0]);checks.append(dict(method=method,study=sig[i]['study'],max_difference=error,same_missing=bool(same_missing),same_labels=bool(labels_same)))
   assert error<1e-10 and same_missing and labels_same,(sid,checks[-1])
 del old;ann=pd.read_csv(OLD/'by_PDO'/sid/'cell_annotations.csv.gz');labels=[];summ=[]
 for i,s in enumerate(sig):
  for method,value in [('ucell_signed',u[i]),('bcs',b[i])]:
   lab,z=classify(value);cid=s['pair_id']+'__'+s['study']+'__'+method;labels.append(lab);z.update(contrast_id=cid,pair_id=s['pair_id'],family=s['family'],study=s['study'],method=method,pdo_id=m.pdo_id,source_id=sid,mean_cycle_S_minus_R=float(ann.cycle_program[lab==4].mean()-ann.cycle_program[lab==3].mean()) if z['status']=='groupable' else np.nan);summ.append(z)
 labels=np.array(labels,np.int8)
 for start in range(0,len(catalog),32):
  stop=min(start+32,len(catalog));ii=[];jj=[]
  for k in range(start,stop):
   for off,value in enumerate([3,4]):
    idx=np.flatnonzero(labels[k]==value);ii.extend(idx);jj.extend([2*(k-start)+off]*len(idx))
  member=sparse.csc_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(cells),2*(stop-start)));counts=(X@member).toarray();assert np.all(counts==np.floor(counts)) and counts.min()>=0 and counts.max()<2**31
  for k in range(start,stop):
   cid=catalog.contrast_id.iloc[k];fp=R/'pseudobulk'/(cid+'.counts.bin');mode='r+' if fp.exists() else 'w+'
   out=np.memmap(fp,dtype='<i4',mode=mode,shape=(NG,24),order='F');out[:,2*pidx:2*pidx+2]=counts[:,2*(k-start):2*(k-start)+2].astype(np.int32);out.flush();del out
 stability=[]
 for k in range(0,NS,2):
  for method,vals,mi in [('ucell_signed',u,0),('bcs',b,1)]:
   ok=np.isfinite(vals[k])&np.isfinite(vals[k+1]);la=labels[k*2+mi];lb=labels[(k+1)*2+mi]
   stability.append(dict(pair_id=sig[k]['pair_id'],family=sig[k]['family'],pdo_id=m.pdo_id,comparison='PRISM_vs_CTRP',method=method,n_common=int(ok.sum()),rho=float(spearmanr(vals[k,ok],vals[k+1,ok]).statistic),S_jaccard=jacc((la==4)&ok,(lb==4)&ok),R_jaccard=jacc((la==3)&ok,(lb==3)&ok)))
  for j in [k,k+1]:
   ok=np.isfinite(u[j])&np.isfinite(b[j]);la=labels[j*2];lb=labels[j*2+1];stability.append(dict(pair_id=sig[j]['pair_id'],family=sig[j]['family'],pdo_id=m.pdo_id,comparison='UCell_vs_BCS',method=sig[j]['study'],n_common=int(ok.sum()),rho=float(spearmanr(u[j,ok],b[j,ok]).statistic),S_jaccard=jacc((la==4)&ok,(lb==4)&ok),R_jaccard=jacc((la==3)&ok,(lb==3)&ok)))
 pd.DataFrame(summ).to_csv(R/'scores'/(sid+'.group_summary.csv'),index=False);pd.DataFrame(stability).to_csv(R/'scores'/(sid+'.stability.csv'),index=False)
 np.savez_compressed(R/'scores'/(sid+'.scores_labels.npz'),ucell=u,bcs=b,labels=labels)
 jsave(done,{'utc':now(),'seconds':time.monotonic()-t,'protocol_sha256':sha(R/'protocol.json'),'n_cells':len(cells),'n_signatures':NS,'real_identity_checks':checks})
 print('SCORED_GROUPED_AGGREGATED',sid,round(time.monotonic()-t,1),'seconds',flush=True)
 del X,u,b,labels,ann,counts,member;gc.collect()
pd.concat([pd.read_csv(R/'scores'/(sid+'.group_summary.csv')) for sid in meta.source_id],ignore_index=True).to_csv(R/'tables/group_summary.csv',index=False)
pd.concat([pd.read_csv(R/'scores'/(sid+'.stability.csv')) for sid in meta.source_id],ignore_index=True).to_csv(R/'tables/score_stability.csv',index=False)
jsave(R/'scoring_complete.json',{'utc':now(),'n_PDO':12,'n_cells':46693,'n_signatures':NS,'n_contrasts':len(catalog),'real_numerical_and_label_equivalence':True,'protocol_sha256':sha(R/'protocol.json')})
event('full_matched_score_group_pipeline','completed',['statistical-analysis','pathway-enrichment'],['protocol.json'],['scoring_complete.json','tables/group_summary.csv','tables/score_stability.csv','pseudobulk/'],'All generated signatures processed with strict tails; real score and label identity checked for each PDO. No new biological inference yet.')
