from common import *
from scipy import sparse
sigs=json.loads((R/"assets/drug_signatures.json").read_text(encoding="utf-8"))

def write_bin(dest,X,genes,cells):
 dest.mkdir(exist_ok=True,parents=True);X=X.tocsc();X.sum_duplicates();X.sort_indices();X.eliminate_zeros()
 assert X.shape==(len(genes),len(cells)) and len(set(genes))==len(genes) and len(set(cells))==len(cells)
 assert np.all(np.isfinite(X.data)) and np.all(X.data>=0) and np.all(X.data==np.floor(X.data))
 X.data.astype('<f8').tofile(dest/'x.bin');X.indices.astype('<i4').tofile(dest/'i.bin');X.indptr.astype('<i4').tofile(dest/'p.bin')
 (dest/'genes.txt').write_text('\n'.join(genes)+'\n',encoding='utf-8');(dest/'cells.txt').write_text('\n'.join(cells)+'\n',encoding='utf-8')
 save(dest/'matrix.json',{'nnz':int(X.nnz),'total_UMI':int(np.sum(X.data,dtype=np.int64)),'shape':list(X.shape)})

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

