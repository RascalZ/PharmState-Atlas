from common import *
import gzip,collections,gc
from scipy import sparse
import anndata as ad
sys.path.insert(0,str(R/'deps'))
import hdf5plugin
for d in ['units','inputs','adaptation','support','models']:(R/d).mkdir(exist_ok=True)
# Use the frozen task-local scoring/IO files; input preparation must not regenerate or overwrite them.
from score_formulas import write_bin
defs=json.loads((R/'assets/proposed_program_gene_sets.json').read_text());sigs=json.loads((R/'assets/drug_signatures.json').read_text());rows=[];coverage=[];checks=[]
def prepare(ds,donor,gsm,X,symbols,cells,author_type,native_var=None,native_obs=None):
 uid=ds+'_'+donor.replace('-','_');dest=R/'units'/uid;dest.mkdir(exist_ok=True)
 X=X.tocsc();X.sum_duplicates();X.eliminate_zeros();assert X.shape==(len(symbols),len(cells))
 assert np.isfinite(X.data).all() and np.min(X.data)>=0 and np.all(X.data==np.floor(X.data))
 total=np.asarray(X.sum(axis=0,dtype=np.int64)).ravel().astype(np.int64,copy=False);assert (total>0).all(),'zero total cells: do not silently remove'
 exact_total=int(np.sum(X.data,dtype=np.int64));assert int(total.sum(dtype=np.int64))==exact_total,'exact sparse data and per-cell totals disagree'
 freq=collections.Counter(symbols);genes=[g if freq[g]==1 else '__AMBIGUOUS_NATIVE_ROW_'+str(i) for i,g in enumerate(symbols)]
 assert len(set(cells))==len(cells);write_bin(dest,X,genes,cells)
 pd.DataFrame({'native_row':np.arange(len(genes)),'native_symbol':symbols,'scoring_axis':genes,'unique_exact':[freq[g]==1 for g in symbols]}).to_csv(dest/'feature_mapping.csv.gz',index=False,compression='gzip')
 ann=pd.DataFrame({'cell_id':cells,'unit_id':uid,'donor_id':ds+'::'+donor,'n_counts':total,'n_genes':np.diff(X.indptr),'author_cell_type':author_type})
 ann.to_csv(dest/'cell_technical.csv.gz',index=False,compression='gzip')
 if native_var is not None:native_var.to_csv(dest/'author_var.csv.gz',compression='gzip')
 if native_obs is not None:native_obs.to_csv(dest/'author_obs.csv.gz',compression='gzip')
 gg=set(genes)
 for program,d in defs.items():
  for version in ['common_raw4','common_raw4_remove_all11']:
   missing=sorted(set(d[version])-gg);coverage.append({'dataset_id':ds,'unit_id':uid,'kind':'program','name':program,'version_or_arm':version,'planned':len(d[version]),'matched':len(set(d[version])&gg),'missing':';'.join(missing),'status':'complete' if not missing else 'HOLD_missing_fixed_program_genes'})
 for s in sigs:
  for arm in ['up','down']:
   n=len(set(s[arm])&gg);coverage.append({'dataset_id':ds,'unit_id':uid,'kind':'drug_signature','name':s['signature_id'],'version_or_arm':arm,'planned':len(s[arm]),'matched':n,'missing':';'.join(sorted(set(s[arm])-gg)),'status':'eligible' if n>=200 else 'HOLD_signature_coverage'})
 row={'dataset_id':ds,'unit_id':uid,'donor_id':ds+'::'+donor,'gsm':gsm,'stratum':'untreated_baseline' if ds=='GSE185214' else 'primary_PDO_nuclei','n_cells':len(cells),'pre_score_hold':'' if len(cells)>=400 else 'fewer_than400_cells','input_file':'inputs/'+uid+'/cells.csv.gz'};rows.append(row)
 check={'unit_id':uid,'shape':list(X.shape),'nnz':int(X.nnz),'total_UMI':exact_total,'finite_nonnegative_integer':True,'unique_cell_axis':True,'unique_scoring_gene_axis':True,'ambiguous_symbols':{g:n for g,n in freq.items() if n>1},'n_counts_range':[float(total.min()),float(total.max())],'author_cells_retained':True};checks.append(check);save(dest/'prepared.json',check)
 print('PREPARED',uid,X.shape,'totalUMI',exact_total,flush=True)
def gbm():
 meta=pd.read_csv(R/'downloads/GSE185214/GSE185214_metadata.txt.gz',sep='\t',dtype=str);assert not meta.CellBarcode.duplicated().any()
 keep=meta.Timepoint.eq('0d')&meta.CART.eq('Untreated')&meta.Tumor.isin(['8539','8673','8977','9057']);sel=meta[keep].copy();source=R/'downloads/GSE185214/GSE185214_scRNAseq_counts.txt.gz'
 with gzip.open(source,'rt') as f:head=f.readline().rstrip().split('\t')
 assert len(head)==len(meta)+1 and set(head[1:])==set(meta.CellBarcode)
 wanted=set(sel.CellBarcode);cells=[x for x in head[1:] if x in wanted];ix=[0]+[i for i,c in enumerate(head) if c in wanted]
 cache=R/'inputs/gbm_baseline.npz';gn=R/'inputs/gbm_genes.json'
 if cache.exists():X=sparse.load_npz(cache);genes=json.loads(gn.read_text())
 else:
  chunks=[];genes=[]
  for j,part in enumerate(pd.read_csv(source,sep='\t',usecols=ix,chunksize=128)):
   genes.extend(part.gene.astype(str));v=part[cells].to_numpy(dtype=np.float64);assert np.isfinite(v).all() and (v>=0).all() and np.all(v==np.floor(v));chunks.append(sparse.csr_matrix(v))
   if j%40==0:print('STREAM_GBM',len(genes),'genes',flush=True)
  X=sparse.vstack(chunks,format='csc');sparse.save_npz(cache,X);save(gn,genes);del chunks;gc.collect()
 md=meta.set_index('CellBarcode').loc[cells]
 gsm={'8539':'GSM5608290','8673':'GSM5608294','8977':'GSM5608301','9057':'GSM5608308'}
 for donor in gsm:
  pos=np.flatnonzero(md.Tumor.eq(donor).to_numpy());ob=md.iloc[pos].copy();types=ob.CellType.replace({'Neoplastic':'malignant'}).to_numpy();prepare('GSE185214',donor,gsm[donor],X[:,pos],genes,ob.index.tolist(),types,native_obs=ob)
 del X;gc.collect()
def pdac(inspect_only=True):
 for p in sorted((R/'downloads/GSE297148').glob('*.h5ad')):
  a=ad.read_h5ad(p,backed='r')
  try:
   print('H5AD',p.name,a.shape,'obs',a.obs.columns.tolist(),'var',a.var.columns.tolist(),'layers',list(a.layers.keys()),flush=True)
   save(R/'metadata'/(p.stem+'_axes.json'),{'path':str(p),'sha256':sha(p),'shape':list(a.shape),'obs_columns':list(a.obs.columns),'var_columns':list(a.var.columns),'obs_head':a.obs.head(3).astype(str).to_dict('records'),'var_head':a.var.head(3).astype(str).to_dict('records'),'layers':list(a.layers.keys()),'uns_keys':list(a.uns.keys())})
   if not inspect_only:
    donor=p.stem.split('_')[2];gsm=p.stem.split('_')[0]
    assert donor in ['HCM-BROD-0110-C25','HCM-CSHL-0073-C25','HCM-CSHL-0078-C25','HCM-CSHL-0089-C25']
    assert a.var['feature_types'].eq('Gene Expression').all() and a.var['genome'].eq('GRCh38').all()
    block=a.file['X'];assert block.attrs['encoding-type']=='csr_matrix'
    X=sparse.csr_matrix((block['data'][:],block['indices'][:],block['indptr'][:]),shape=a.shape).T.tocsc();X.check_format(full_check=True)
    prepare('GSE297148',donor,gsm,X,a.var_names.astype(str).tolist(),a.obs_names.astype(str).tolist(),['author_malignant_map_not_available']*a.n_obs,native_var=a.var.copy(),native_obs=a.obs.copy());del X;gc.collect()
  finally:a.file.close()
if __name__=='__main__':
 import argparse
 pa=argparse.ArgumentParser();pa.add_argument('mode',choices=['gbm','pdac_inspect','pdac']);args=pa.parse_args()
 if args.mode=='gbm':
  gbm();pd.DataFrame(rows).to_csv(R/'metadata/gbm_units.csv',index=False);pd.DataFrame(coverage).to_csv(R/'metadata/gbm_coverage.csv',index=False);save(R/'checks/gbm_input_checks.json',checks)
 elif args.mode=='pdac_inspect':pdac()
 else:
  pdac(False);pd.DataFrame(rows).to_csv(R/'metadata/pdac_units.csv',index=False);pd.DataFrame(coverage).to_csv(R/'metadata/pdac_coverage.csv',index=False);save(R/'checks/pdac_input_checks.json',checks)
