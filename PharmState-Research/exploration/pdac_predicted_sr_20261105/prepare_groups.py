from pathlib import Path
import sys,json,hashlib,gzip,gc,datetime,itertools,time
R=Path(__file__).resolve().parent;P=R.parents[2];OLD=P/'PharmState-Research/scoring/signature_validation_20261105';DEP=P/'PharmState-Research/expression/GSE217956'
sys.path.insert(0,str(DEP/'.validation_deps'));sys.path.insert(0,str(DEP/'.scipy_compat'))
import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import spearmanr
cfg=json.loads((R/'protocol.json').read_text(encoding='utf-8'));sig=json.loads((R/'assets/drug_signatures.json').read_text(encoding='utf-8'))
markers=json.loads((R/'assets/lineage_markers.json').read_text(encoding='utf-8'));programs=json.loads((R/'assets/state_programs.json').read_text(encoding='utf-8'))
oldmanifest={x['path'].replace('\\','/'):x['sha256'] for x in json.loads((OLD/'delivery_manifest.json').read_text(encoding='utf-8'))['files']}
meta=pd.read_csv(P/'NEW/data/benchmark_candidates/PDAC_Krieger2021/derived_v2/pilot12_metadata.csv')
methods=['ucell_signed','bcs'];program_names=list(programs)
def save(path,obj):path.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
def hash_file(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def classify(values,q):
 a=np.asarray(values,float);finite=np.isfinite(a);v=a[finite];labels=np.full(len(a),'not_scored',dtype=object);reason=np.full(len(a),'previous_score_not_eligible_or_missing',dtype=object)
 lo=hi=np.nan;why='';nr=ns=0
 if len(v)<400:why='fewer_than400_finite_cells'
 elif len(np.unique(v))<4:why='fewer_than4_distinct_scores'
 else:
  lo,hi=np.quantile(v,[q,1-q],method='linear');nr=int((v<lo).sum());ns=int((v>hi).sum())
  if lo>=hi:why='collapsed_quantile_boundaries'
  elif min(nr,ns)<100:why='fewer_than100_cells_in_either_strict_tail'
 if why:labels[finite]='unclassifiable';reason[finite]=why
 else:
  labels[finite]='middle';reason[finite]='between_quantiles'
  boundary=finite&((a==lo)|(a==hi));labels[boundary]='boundary_tie';reason[boundary]='exact_quantile_boundary_not_split'
  low=finite&(a<lo);high=finite&(a>hi);labels[low]='pred_R';labels[high]='pred_S';reason[low|high]='relative_within_PDO_tail'
 return labels,reason,{'q_low':lo,'q_high':hi,'n_finite':len(v),'n_distinct':len(np.unique(v)),'n_zero':int((v==0).sum()),'n_R':int((labels=='pred_R').sum()),'n_S':int((labels=='pred_S').sum()),'n_middle':int((labels=='middle').sum()),'n_boundary':int((labels=='boundary_tie').sum()),'n_unclassifiable':int((labels=='unclassifiable').sum()),'status':why or 'groupable'}
def jacc(a,b,universe):
 a=np.asarray(a)&universe;b=np.asarray(b)&universe;u=(a|b).sum();return float((a&b).sum()/u) if u else np.nan

# Deterministic tied/degenerate boundary checks, not scientific validation.
t=np.repeat(np.arange(8),100);lab,_,st=classify(t,.25);assert not any((t==st['q_low'])&(lab=='pred_R'))
assert classify(np.zeros(800),.25)[2]['status']=='fewer_than4_distinct_scores'
assert classify(np.arange(200),.25)[2]['status']=='fewer_than400_finite_cells'
save(R/'group_rule_checks.json',{'status':'PASS','ties_never_split':True,'degenerate_and_small_samples_not_grouped':True})

for m in meta.to_dict('records'):
 sid,pdo=m['source_id'],m['pdo_id'];out=R/'by_PDO'/sid;out.mkdir(parents=True,exist_ok=True)
 if (out/'complete.json').exists():print(sid,'REUSE_COMPLETED',flush=True);continue
 t0=time.monotonic();f=OLD/'inputs'/sid
 for name in ['x.bin','i.bin','p.bin','genes.txt','cells.txt','cell_scores.csv.gz']:
  assert hash_file(f/name)==oldmanifest[f'inputs/{sid}/{name}'],(sid,name)
 genes=(f/'genes.txt').read_text(encoding='utf-8').splitlines();cells=(f/'cells.txt').read_text(encoding='utf-8').splitlines();gi={g:i for i,g in enumerate(genes)}
 x=np.fromfile(f/'x.bin',dtype='<f8');i=np.fromfile(f/'i.bin',dtype='<i4');p=np.fromfile(f/'p.bin',dtype='<i4');X=sparse.csc_matrix((x,i,p),shape=(len(genes),len(cells)))
 qc=pd.read_csv(f/'cell_metadata.csv',index_col='source_barcode').loc[cells]
 ann=pd.DataFrame({'cell':cells,'cell_id':qc.cell_id.to_numpy(),'pdo_id':pdo,'n_counts':qc.n_counts.to_numpy(),'n_genes':qc.n_genes.to_numpy(),'mitochondrial_fraction':qc.mitochondrial_fraction.to_numpy(),'malignancy':'not_assessed'})
 totals=qc.n_counts.to_numpy();assert np.array_equal(np.asarray(X.sum(axis=0)).ravel(),totals)
 supports=[];coverage=[]
 for name,definition in markers.items():
  matched=[g for g in definition['genes'] if g in gi];indices=[gi[g] for g in matched];expr=X[indices,:].toarray();det=(expr>0).sum(axis=0)
  anchor_idx=[gi[g] for g in definition['anchors'] if g in gi];anch=np.asarray((X[anchor_idx,:]>0).sum(axis=0)).ravel()>0
  ann[name+'_detected_markers']=det;supports.append((det>=definition['minimum_detected'])&anch)
  coverage.append({'set':name,'kind':'lineage','n_original':len(definition['genes']),'n_exact_matched':len(matched),'missing':';'.join(g for g in definition['genes'] if g not in gi)})
 support=np.column_stack(supports);n_support=support.sum(axis=1);lineage=np.full(len(cells),'unresolved',object)
 for j,name in enumerate(markers):lineage[(n_support==1)&support[:,j]]=name+'_marker_supported'
 lineage[n_support>1]='ambiguous_marker_mix';ann['lineage_evidence']=lineage
 for name,gset in programs.items():
  matched=[g for g in gset if g in gi];expr=X[[gi[g] for g in matched],:].toarray();det=(expr>0).sum(axis=0)
  ann[name]=np.log1p(expr*(10000/totals)[None,:]).mean(axis=0);ann[name+'_detected_genes']=det
  coverage.append({'set':name,'kind':'program','n_original':len(gset),'n_exact_matched':len(matched),'missing':';'.join(g for g in gset if g not in gi)})
 cq=float(ann.cycle_program.quantile(.75));eq=float(ann.EMT_program.quantile(.75));ch=ann.cycle_program.to_numpy()>cq;eh=ann.EMT_program.to_numpy()>eq
 ann['relative_state']=['cycle_'+('high' if a else 'low')+'__EMT_'+('high' if b else 'low') for a,b in zip(ch,eh)]
 ann['epithelial_relative_state']=np.where(lineage=='epithelial_marker_supported',ann.relative_state,'not_epithelial_supported')
 ann.to_csv(out/'cell_annotations.csv.gz',index=False,compression='gzip');pd.DataFrame(coverage).to_csv(out/'annotation_gene_coverage.csv',index=False)
 score=pd.read_csv(f/'cell_scores.csv.gz');by={key:df.set_index('cell').loc[cells] for key,df in score.groupby('signature_id',sort=False)}
 labels={};group_summary=[];pbcols=[];pbmeta=[];contrast_meta={};compositions=[];program_summary=[];stability=[];cross=[];consensus_records=[]
 def aggregate_definition(contrast,s,method,q,labels_for_group,stratum='culture',mincells=100,family=''):
  contrast_meta[contrast]={'contrast_id':contrast,'drug':s['measured_drug'],'signature_id':s['signature_id'],'study':s['study'],'method':method,'tail_fraction':q,'stratum':stratum,'min_cells_per_group':mincells,'primary_signature':s['primary_for_drug'],'family':family}
  mask=np.ones(len(cells),bool) if stratum=='culture' else ann.epithelial_relative_state.to_numpy()==stratum
  for group in ['pred_R','pred_S']:
   idx=np.flatnonzero((labels_for_group==group)&mask);sample_id=f'{pdo}__{contrast}__{group}';sub=ann.iloc[idx]
   rec={'sample_id':sample_id,'pdo_id':pdo,'source_id':sid,'contrast_id':contrast,'group':group,'n_cells':len(idx),'cell_requirement_met':len(idx)>=mincells,'mean_log_UMI':float(np.log1p(sub.n_counts).mean()) if len(idx) else np.nan,'mean_n_genes':float(sub.n_genes.mean()) if len(idx) else np.nan,'mean_cycle_program':float(sub.cycle_program.mean()) if len(idx) else np.nan,'mean_EMT_program':float(sub.EMT_program.mean()) if len(idx) else np.nan,'count_column':len(pbcols) if len(idx) else -1}
   if len(idx):pbcols.append(idx)
   pbmeta.append(rec)
   if stratum=='culture' and s['primary_for_drug'] and q==.25 and method in methods:
    for column in ['lineage_evidence','relative_state']:
     for category in sorted(ann[column].unique()):compositions.append({'pdo_id':pdo,'drug':s['measured_drug'],'method':method,'group':group,'category_type':column,'category':category,'n_cells':len(idx),'n_category':int((sub[column]==category).sum()),'fraction':float((sub[column]==category).mean()) if len(idx) else np.nan})
    for program in ['cycle_program','EMT_program','hypoxia_program','apoptosis_program','n_counts','n_genes']:
     program_summary.append({'pdo_id':pdo,'drug':s['measured_drug'],'method':method,'group':group,'program':program,'n_cells':len(idx),'mean':float(sub[program].mean()) if len(idx) else np.nan})
 with gzip.open(out/'cell_prediction_labels.csv.gz','wt',encoding='utf-8',newline='') as handle:
  first=True
  for s in sig:
   sf=by[s['signature_id']];qs=[.25,.2,.3] if s['primary_for_drug'] else [.25]
   for method in methods:
    values=sf[method].to_numpy()
    for q in qs:
     lab,reason,summary=classify(values,q);labels[(s['signature_id'],method,q)]=lab
     group_summary.append({'pdo_id':pdo,'drug':s['measured_drug'],'signature_id':s['signature_id'],'method':method,'tail_fraction':q,'primary_signature':s['primary_for_drug'],**summary})
     table=pd.DataFrame({'cell_id':ann.cell_id,'pdo_id':pdo,'drug':s['measured_drug'],'signature_id':s['signature_id'],'study':s['study'],'method':method,'tail_fraction':q,'continuous_score':values,'predicted_label':lab,'label_reason':reason})
     table.to_csv(handle,index=False,header=first);first=False
     contrast=f"{s['measured_drug']}__{method}__q{int(q*100)}__{s['signature_id']}__culture"
     family=('primary_U25' if method=='ucell_signed' and q==.25 else f'primary_source_{method}_q{int(q*100)}') if s['primary_for_drug'] else f'alternative_source_{method}'
     aggregate_definition(contrast,s,method,q,lab,family=family)
   finite=np.isfinite(sf.ucell_signed)&np.isfinite(sf.bcs)
   stability.append({'pdo_id':pdo,'drug':s['measured_drug'],'signature_id':s['signature_id'],'kind':'method','comparison':'UCell_vs_BCS','n_common':int(finite.sum()),'rho':float(spearmanr(sf.loc[finite,'ucell_signed'],sf.loc[finite,'bcs']).statistic),'S_jaccard':jacc(labels[(s['signature_id'],'ucell_signed',.25)]=='pred_S',labels[(s['signature_id'],'bcs',.25)]=='pred_S',finite.to_numpy()),'R_jaccard':jacc(labels[(s['signature_id'],'ucell_signed',.25)]=='pred_R',labels[(s['signature_id'],'bcs',.25)]=='pred_R',finite.to_numpy())})
   for q in qs:
    u=labels[(s['signature_id'],'ucell_signed',q)];b=labels[(s['signature_id'],'bcs',q)]
    counts=pd.crosstab(pd.Series(u,name='UCell'),pd.Series(b,name='Beyondcell'))
    for ul in counts.index:
     for bl in counts.columns:cross.append({'pdo_id':pdo,'drug':s['measured_drug'],'signature_id':s['signature_id'],'tail_fraction':q,'UCell_label':ul,'BCS_label':bl,'n_cells':int(counts.loc[ul,bl])})
   if s['primary_for_drug']:
    u=labels[(s['signature_id'],'ucell_signed',.25)];b=labels[(s['signature_id'],'bcs',.25)];cons=np.full(len(cells),'not_consensus',object)
    cons[(u=='pred_S')&(b=='pred_S')]='pred_S';cons[(u=='pred_R')&(b=='pred_R')]='pred_R'
    category=np.full(len(cells),'middle_or_boundary',object);category[(np.isin(u,['pred_S','pred_R'])^np.isin(b,['pred_S','pred_R']))]='single_method_tail';category[((u=='pred_S')&(b=='pred_R'))|((u=='pred_R')&(b=='pred_S'))]='opposite_predictions';category[~finite]='not_comparable';category[cons=='pred_S']='consensus_S';category[cons=='pred_R']='consensus_R'
    consensus_records.append(pd.DataFrame({'cell_id':ann.cell_id,'pdo_id':pdo,'drug':s['measured_drug'],'signature_id':s['signature_id'],'UCell_label':u,'BCS_label':b,'agreement_label':category}))
    aggregate_definition(f"{s['measured_drug']}__consensus__q25__{s['signature_id']}__culture",s,'consensus',.25,cons,family='consensus25')
    for state in ['cycle_low__EMT_low','cycle_low__EMT_high','cycle_high__EMT_low','cycle_high__EMT_high']:
     aggregate_definition(f"{s['measured_drug']}__ucell_signed__q25__{s['signature_id']}__{state}",s,'ucell_signed',.25,u,stratum=state,mincells=50,family='within_state_'+state)
    for method in methods:
     base=labels[(s['signature_id'],method,.25)]
     for q in [.2,.3]:
      other=labels[(s['signature_id'],method,q)];uni=np.isfinite(sf[method].to_numpy())
      stability.append({'pdo_id':pdo,'drug':s['measured_drug'],'signature_id':s['signature_id'],'kind':'threshold','comparison':f'{method}_q{int(q*100)}_vs25','n_common':int(uni.sum()),'rho':np.nan,'S_jaccard':jacc(base=='pred_S',other=='pred_S',uni),'R_jaccard':jacc(base=='pred_R',other=='pred_R',uni)})
 for s in sig:
  if s['primary_for_drug']:continue
  base=next(a for a in sig if a['primary_for_drug'] and a['measured_drug']==s['measured_drug'])
  for method in methods:
   a=by[base['signature_id']][method].to_numpy();b=by[s['signature_id']][method].to_numpy();un=np.isfinite(a)&np.isfinite(b)
   la=labels[(base['signature_id'],method,.25)];lb=labels[(s['signature_id'],method,.25)]
   stability.append({'pdo_id':pdo,'drug':s['measured_drug'],'signature_id':s['signature_id'],'kind':'source','comparison':f"{method}_{s['study']}_vs_{base['study']}",'n_common':int(un.sum()),'rho':float(spearmanr(a[un],b[un]).statistic),'S_jaccard':jacc(la=='pred_S',lb=='pred_S',un),'R_jaccard':jacc(la=='pred_R',lb=='pred_R',un)})
 overlap=[]
 for a,b in itertools.combinations([s for s in sig if s['primary_for_drug']],2):
  for method in methods:
   la=labels[(a['signature_id'],method,.25)];lb=labels[(b['signature_id'],method,.25)];un=np.isfinite(by[a['signature_id']][method].to_numpy())&np.isfinite(by[b['signature_id']][method].to_numpy())
   for ga,gb in [('pred_S','pred_S'),('pred_R','pred_R'),('pred_S','pred_R'),('pred_R','pred_S')]:overlap.append({'pdo_id':pdo,'drug_A':a['measured_drug'],'drug_B':b['measured_drug'],'method':method,'group_A':ga,'group_B':gb,'n_common_scored':int(un.sum()),'jaccard':jacc(la==ga,lb==gb,un)})
 row_idx=np.concatenate(pbcols);col_idx=np.concatenate([np.full(len(a),j) for j,a in enumerate(pbcols)])
 membership=sparse.csc_matrix((np.ones(len(row_idx),dtype=np.int64),(row_idx,col_idx)),shape=(len(cells),len(pbcols)))
 bulk=(X@membership).toarray();assert np.all(bulk==np.floor(bulk)) and np.all(bulk>=0)
 np.save(out/'pseudobulk_counts.npy',np.asfortranarray(bulk.astype(np.int64)))
 pd.DataFrame(pbmeta).to_csv(out/'pseudobulk_samples.csv',index=False);pd.DataFrame(contrast_meta.values()).to_csv(out/'contrast_definitions.csv',index=False)
 for name,rows in [('group_summary.csv',group_summary),('method_label_crosstabs.csv',cross),('grouping_stability.csv',stability),('cross_drug_overlap.csv',overlap),('state_composition.csv',compositions),('program_group_means.csv',program_summary)]:pd.DataFrame(rows).to_csv(out/name,index=False)
 pd.concat(consensus_records,ignore_index=True).to_csv(out/'consensus_labels.csv.gz',index=False,compression='gzip')
 save(out/'complete.json',{'pdo_id':pdo,'n_cells':len(cells),'n_contrasts':len(contrast_meta),'n_bulk_columns':len(pbcols),'cycle_program_Q75':cq,'EMT_program_Q75':eq,'source_hashes_verified':True,'counts_unchanged_and_integer':True,'annotation':'marker-supported, malignancy not assessed','seconds':round(time.monotonic()-t0,1)})
 print(sid,'COMPLETE',len(cells),'cells',len(contrast_meta),'contrasts',round(time.monotonic()-t0,1),'sec',flush=True)
 del X,x,i,p,bulk,membership,by,score,ann,pbcols,labels,table,consensus_records;gc.collect()

for name in ['group_summary.csv','method_label_crosstabs.csv','grouping_stability.csv','cross_drug_overlap.csv','state_composition.csv','program_group_means.csv','pseudobulk_samples.csv']:
 pd.concat([pd.read_csv(R/'by_PDO'/s/name) for s in meta.source_id],ignore_index=True).to_csv(R/name,index=False)
genes=(OLD/'inputs'/meta.source_id.iloc[0]/'genes.txt').read_text(encoding='utf-8').splitlines()
assert len(genes)==32738 and len(set(genes))==32738
for sid in meta.source_id:
 assert (OLD/'inputs'/sid/'genes.txt').read_text(encoding='utf-8').splitlines()==genes,('gene_axis_mismatch',sid)
defs=pd.read_csv(R/'by_PDO'/meta.source_id.iloc[0]/'contrast_definitions.csv');samples=pd.read_csv(R/'pseudobulk_samples.csv')
matrix={sid:np.load(R/'by_PDO'/sid/'pseudobulk_counts.npy',mmap_mode='r') for sid in meta.source_id}
dest=R/'pseudobulk';dest.mkdir(exist_ok=True);catalog=[]
for row in defs.to_dict('records'):
 cid=row['contrast_id'];ss=samples[samples.contrast_id==cid].copy();good=ss.groupby('pdo_id').apply(lambda z:len(z)==2 and z.cell_requirement_met.all() and (z.count_column>=0).all(),include_groups=False)
 keep=good[good].index;ss['paired_PDO_eligible']=ss.pdo_id.isin(keep);ss.to_csv(dest/(cid+'.all_samples.csv'),index=False)
 use=ss[ss.paired_PDO_eligible].sort_values(['pdo_id','group']);row['n_complete_PDO_pairs']=len(keep)
 if len(keep)<6:
  row['status']='not_tested_insufficient_pairs';save(dest/(cid+'.not_tested.json'),row)
 else:
  arrays=[matrix[z.source_id][:,int(z.count_column)] for z in use.itertuples()];counts=np.column_stack(arrays)
  assert counts.shape==(32738,len(keep)*2) and np.all(counts.sum(axis=0)>0)
  pd.DataFrame(counts,index=genes,columns=use.sample_id).to_csv(dest/(cid+'.counts.csv.gz'),compression='gzip')
  use.to_csv(dest/(cid+'.samples.csv'),index=False);row['status']='ready_for_preflight'
 catalog.append(row)
pd.DataFrame(catalog).to_csv(R/'contrast_catalog.csv',index=False)
save(R/'preparation_complete.json',{'PDOs':12,'cells':46693,'contrasts':len(catalog),'ready_contrasts':sum(x['status']=='ready_for_preflight' for x in catalog),'not_tested_contrasts':sum(x['status']!='ready_for_preflight' for x in catalog),'legacy_outputs_overwritten':False})
print('ALL12_GROUPS_AND_PSEUDOBULK_COMPLETE',flush=True)
