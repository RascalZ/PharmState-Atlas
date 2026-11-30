from pathlib import Path
import sys,os,json,hashlib,datetime,subprocess,gc,time
R=Path(__file__).resolve().parent;P=R.parents[2]
DEP=P/'PharmState-Research/expression/GSE217956'
sys.path.insert(0,str(DEP/'.validation_deps'));sys.path.insert(0,str(DEP/'.scipy_compat'))
import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import spearmanr

D=P/'NEW/data/benchmark_candidates/PDAC_Krieger2021/derived_v2'
S=P/'NEW/data/benchmark_candidates/PDAC_Krieger2021/source'
sig=json.loads((R/'signatures.json').read_text(encoding='utf-8'))
protocol_hash=hashlib.sha256((R/'protocol.json').read_bytes()).hexdigest()
assert protocol_hash==json.loads((R/'protocol_freeze.json').read_text(encoding='utf-8'))['protocol_sha256']
release=json.loads((P/'PharmState-Research/eligibility/r1_input_completion_20261105/input_release.json').read_text(encoding='utf-8'))
pdac=next(x for x in release['datasets'] if x['dataset_id']=='Krieger2021_PDAC')
expected={x['source_id']:x['raw_csv']['sha256'] for x in pdac['matrices']}
meta=pd.read_csv(D/'pilot12_metadata.csv')
def hash_file(f):
    h=hashlib.sha256()
    with f.open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()
def save(path,obj):path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
for row in meta.to_dict('records'):
    sid,pdo=row['source_id'],row['pdo_id'];folder=R/'inputs'/sid;folder.mkdir(parents=True,exist_ok=True)
    done=folder/'complete.json'
    if done.exists():
        receipt=json.loads(done.read_text(encoding='utf-8'))
        assert receipt['protocol_sha256']==protocol_hash
        assert hash_file(folder/'cell_scores.csv.gz')==receipt['cell_scores_sha256']
        print(sid,'REUSED_COMPLETED',flush=True);continue
    start=time.monotonic();src=S/f'{sid}_counts_full.csv'
    sha=hash_file(src);assert sha==expected[sid],sid+' source hash mismatch'
    qc=pd.read_csv(D/f'{sid}_cell_qc.csv',index_col='source_barcode')
    header=list(pd.read_csv(src,nrows=0).columns); gene_col=header[0]
    cells=[x for x in header[1:] if bool(qc.loc[x,'pass_qc'])]
    assert len(cells)==row['n_cells'];q=qc.loc[cells].copy()
    mats=[];genes=[]
    for chunk in pd.read_csv(src,usecols=[gene_col]+cells,chunksize=512):
        g=chunk.pop(gene_col).astype(str).tolist();a=chunk.to_numpy()
        assert np.all(np.isfinite(a)) and np.all(a>=0) and np.all(a==np.floor(a))
        mats.append(sparse.csr_matrix(a.astype(np.int32)));genes.extend(g)
    X=sparse.vstack(mats,format='csr');del mats,chunk,a;gc.collect()
    assert X.shape==(32738,len(cells)) and len(set(genes))==32738
    totals=np.asarray(X.sum(axis=0)).ravel();det=np.asarray((X>0).sum(axis=0)).ravel()
    assert np.array_equal(totals,q.n_counts.to_numpy()) and np.array_equal(det,q.n_genes.to_numpy())
    means=pd.read_csv(D/f'{sid}_means.csv',index_col=0).loc[genes]
    rawmean=np.asarray(X.mean(axis=1)).ravel();cpmean=np.asarray(X @ (10000/totals)).ravel()/len(cells)
    assert np.max(np.abs(rawmean-means.raw_counts_group_mean.to_numpy()))<1e-9
    assert np.max(np.abs(cpmean-means.cp10k_linear_group_mean.to_numpy()))<1e-9
    q.to_csv(folder/'cell_metadata.csv',index=True)
    (folder/'genes.txt').write_text('\n'.join(genes)+'\n',encoding='utf-8')
    (folder/'cells.txt').write_text('\n'.join(cells)+'\n',encoding='utf-8')
    csc=X.tocsc();csc.data.astype('<f8').tofile(folder/'x.bin');csc.indices.astype('<i4').tofile(folder/'i.bin');csc.indptr.astype('<i4').tofile(folder/'p.bin')
    save(folder/'matrix.json',{'nnz':int(X.nnz),'n_genes':len(genes),'n_cells':len(cells),'total_UMI':int(totals.sum()),'source_sha256':sha})
    del csc;gc.collect()
    pd.DataFrame(X[:,:3].toarray(),index=genes,columns=[f'{sid}:{c}' for c in cells[:3]]).to_csv(folder/'fixture_counts.csv')
    gi={g:i for i,g in enumerate(genes)};records=[]
    for s in sig:
        arms={};detected={}
        for arm in ('up','down'):
            idx=[gi[g] for g in s[arm] if g in gi]
            y=X[idx,:].toarray().astype(np.float64)
            detected[arm]=(y>0).sum(axis=0)
            y=np.log1p(y*(10000/totals)[None,:])
            sm=y.sum(axis=0);avg=y.mean(axis=0);sd=y.std(axis=0,ddof=1)
            with np.errstate(divide='ignore',invalid='ignore'):
                arms[arm]=avg*(sm-sd)/(avg+sd)
        n_detect=detected['up']+detected['down'];eligible=n_detect>=50
        # Match author NaN arithmetic and rounding before PDO aggregation.
        both_missing=np.isnan(arms['up'])&np.isnan(arms['down'])
        bcs=np.nan_to_num(arms['up'],nan=0)-np.nan_to_num(arms['down'],nan=0)
        bcs=np.round(bcs,2);bcs[both_missing|~eligible]=np.nan
        records.append(pd.DataFrame({'cell':cells,'cell_id':q.cell_id.to_numpy(),'pdo_id':pdo,'signature_id':s['signature_id'],'drug':s['measured_drug'],'study':s['study'],'primary_signature':s['primary_for_drug'],'eligible':eligible,'detected_up':detected['up'],'detected_down':detected['down'],'bcs':bcs,'n_counts':totals,'n_genes':det,'mitochondrial_fraction':q.mitochondrial_fraction.to_numpy()}))
    del X,y,means;gc.collect()
    print(sid,'INPUT_VERIFIED_AND_BCS',round(time.monotonic()-start,1),'seconds; official UCell starts',flush=True)
    env=os.environ.copy();env['OMP_NUM_THREADS']='1';env['OPENBLAS_NUM_THREADS']='1'
    with (folder/'R_execution.log').open('w',encoding='utf-8') as log:
        completed=subprocess.run(['D:/Env/R-4.4.0/bin/Rscript.exe','score_ucell.R',str(Path('inputs')/sid)],cwd=R,stdout=log,stderr=subprocess.STDOUT,env=env)
    if completed.returncode:raise RuntimeError(f'UCell failed for {sid}; see R_execution.log')
    u=pd.read_csv(folder/'ucell.csv',index_col='cell').loc[cells]
    for frame,s in zip(records,sig):
        up=u[s['signature_id']+'__up'].to_numpy();dn=u[s['signature_id']+'__down'].to_numpy()
        assert np.all(np.isfinite(up)) and np.all(np.isfinite(dn))
        frame['ucell_up']=up;frame['ucell_down']=dn
        frame['ucell_signed']=np.where(frame.eligible,up-dn,np.nan)
    out=pd.concat(records,ignore_index=True)
    out.to_csv(folder/'cell_scores.csv.gz',index=False,compression='gzip')
    sums=[];corrs=[]
    for signature,frame in out.groupby('signature_id',sort=False):
        valid=frame[frame.eligible];n=len(valid)
        rec={'pdo_id':pdo,'source_id':sid,'signature_id':signature,'drug':frame.drug.iloc[0],'study':frame.study.iloc[0],'primary_signature':bool(frame.primary_signature.iloc[0]),'n_cells':len(frame),'n_eligible':n,'eligible_fraction':n/len(frame),'median_n_counts':float(np.median(totals)),'median_n_genes':float(np.median(det)),'median_detected_up':float(frame.detected_up.median()),'median_detected_down':float(frame.detected_down.median()),'ucell_signed':float(valid.ucell_signed.median()) if n>=100 else None,'bcs':float(valid.bcs.median()) if n>=100 else None}
        sums.append(rec)
        for method in ('ucell_signed','bcs'):
            for cov in ('n_counts','n_genes'):
                rho=float(spearmanr(valid[method],valid[cov]).statistic) if n>2 else np.nan
                corrs.append({'pdo_id':pdo,'signature_id':signature,'method':method,'covariate':cov,'n_cells':n,'spearman_rho':rho})
    pd.DataFrame(sums).to_csv(folder/'PDO_scores.csv',index=False)
    pd.DataFrame(corrs).to_csv(folder/'within_PDO_technical_correlations.csv',index=False)
    save(done,{'status':'SCORED_NOT_YET_EFFICACY_VALIDATED','protocol_sha256':protocol_hash,'source_sha256':sha,'cell_scores_sha256':hash_file(folder/'cell_scores.csv.gz'),'n_cells':len(cells),'n_signatures':11,'time_seconds':round(time.monotonic()-start,2),'completed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
    print(sid,'COMPLETE',len(cells),'cells',round(time.monotonic()-start,1),'seconds',flush=True)
    del out,records,u,frame,valid,up,dn,arms,detected;gc.collect()
all_scores=pd.concat([pd.read_csv(R/'inputs'/sid/'PDO_scores.csv') for sid in meta.source_id],ignore_index=True)
assert len(all_scores)==132 and all_scores.groupby('pdo_id').n_cells.first().sum()==46693
all_scores.to_csv(R/'PDO_signature_scores.csv',index=False)
pd.concat([pd.read_csv(R/'inputs'/sid/'within_PDO_technical_correlations.csv') for sid in meta.source_id],ignore_index=True).to_csv(R/'within_PDO_technical_correlations.csv',index=False)
save(R/'scoring_complete.json',{'n_PDO':12,'n_cells':46693,'n_signatures':11,'n_PDO_signature_rows':132,'methods':['official_UCell_2.8.0_derived_signed_contrast','Beyondcell_formula_pending_author_crosscheck'],'response_outcomes_read_during_scoring':False,'numpy':np.__version__,'pandas':pd.__version__})
print('ALL12_SCORING_COMPLETE',flush=True)
