from pathlib import Path
import sys,json,hashlib,ast,typing,warnings
R=Path(__file__).resolve().parent;P=R.parents[2];DEP=P/'PharmState-Research/expression/GSE217956'
sys.path.insert(0,str(DEP/'.validation_deps'));sys.path.insert(0,str(DEP/'.scipy_compat'))
import numpy as np,pandas as pd
from scipy.stats import rankdata,spearmanr
cfg=json.loads((R/'protocol.json').read_text(encoding='utf-8'))
primary_endpoint_key=cfg['primary_endpoint'].split(',')[0].strip()
assert primary_endpoint_key=='proliferation_inhibition_AUC'
assert hashlib.sha256((R/'protocol.json').read_bytes()).hexdigest()==json.loads((R/'protocol_freeze.json').read_text(encoding='utf-8'))['protocol_sha256']
assert json.loads((R/'algorithm_crosscheck.json').read_text(encoding='utf-8'))['status']=='PASS'
score=pd.read_csv(R/'PDO_signature_scores.csv')
response=pd.read_csv(P/'NEW/data/benchmark_candidates/PDAC_Krieger2021/derived_v2/measured_responses_pilot12.csv')
assert len(response)==72 and not response.duplicated(['pdo_id','drug']).any()
sigs=json.loads((R/'signatures.json').read_text(encoding='utf-8'))
donors=sorted(score.pdo_id.unique());drugs=list(cfg['primary_signatures']);methods=['ucell_signed','bcs']
columns=[{'method':m,'signature_id':s['signature_id'],'drug':s['measured_drug'],'study':s['study'],'primary_signature':s['primary_for_drug']} for m in methods for s in sigs]
X=np.column_stack([score.pivot(index='pdo_id',columns='signature_id',values=c['method']).loc[donors,c['signature_id']].to_numpy() for c in columns])
selected={m:np.array([i for i,c in enumerate(columns) if c['method']==m and c['primary_signature']]) for m in methods}
assert all(len(a)==6 for a in selected.values())
if not np.all(np.isfinite(X)):
    missing=[columns[j]|{'pdo_id':donors[i]} for i,j in np.argwhere(~np.isfinite(X))]
    (R/'non_evaluable_scores.json').write_text(json.dumps(missing,indent=2),encoding='utf-8')
    raise RuntimeError('Non-evaluable PDO/signature; report explicitly, do not relax frozen threshold')

def ranked_unit(a,axis=0):
    b=rankdata(a,axis=axis,method='average');b-=b.mean(axis=axis,keepdims=True)
    den=np.sqrt((b*b).sum(axis=axis,keepdims=True))
    return np.divide(b,den,out=np.full_like(b,np.nan),where=den>0)
def rho_cols(a,b):return (ranked_unit(a,0)*ranked_unit(b,0)).sum(axis=0)
def holm(p):
    p=np.array(p,float);order=np.argsort(p);adjust=np.minimum(1,np.maximum.accumulate(p[order]*(len(p)-np.arange(len(p)))))
    out=np.empty_like(adjust);out[order]=adjust;return out
def clean(obj):
    if isinstance(obj,dict):return {str(k):clean(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):return [clean(x) for x in obj]
    if isinstance(obj,np.ndarray):return clean(obj.tolist())
    if isinstance(obj,(np.floating,float)):return float(obj) if np.isfinite(obj) else None
    if isinstance(obj,np.integer):return int(obj)
    if isinstance(obj,np.bool_):return bool(obj)
    return obj
def save(name,obj):(R/name).write_text(json.dumps(clean(obj),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

# Invoke unchanged, targeted skill helper functions with plot=False. Only the
# required AST nodes are loaded because its module imports unavailable Matplotlib.
helper=P/'.agents/skills/statistical-analysis/scripts/assumption_checks.py'
tree=ast.parse(helper.read_text(encoding='utf-8'))
nodes=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['_array','_clean','detect_outliers']]
ns={'np':np,'pd':pd,**{k:getattr(typing,k) for k in ['Dict','List','Optional','Union']}}
exec(compile(ast.Module(body=nodes,type_ignores=[]),str(helper),'exec'),ns)
assert len(nodes)==3

perdrug=[];globalrows=[];loorows=[];diagrows=[];desc=[];partialrows=[]
bootstrap_indices=np.random.default_rng(20261106).integers(0,12,size=(20000,12))
rx=ranked_unit(X,0)
for endpoint in ['proliferation_inhibition_AUC','death_AUC']:
    yy=response.pivot(index='pdo_id',columns='drug',values=endpoint).loc[donors,drugs]
    Y=np.column_stack([yy[c['drug']].to_numpy() for c in columns]);ry=ranked_unit(Y,0)
    assert np.all(np.isfinite(Y))
    observed=(rx*ry).sum(axis=0);assert np.all(np.isfinite(observed))
    counts=np.zeros(len(columns),int);globalcounts={m:0 for m in methods};rng=np.random.default_rng(20261105)
    for begin in range(0,99999,1000):
        b=min(1000,99999-begin);perm=np.argsort(rng.random((b,12)),axis=1)
        rr=np.einsum('bnd,nd->bd',ry[perm],rx)
        counts+=(np.abs(rr)>=np.abs(observed)[None,:]-1e-12).sum(axis=0)
        for method,idx in selected.items():globalcounts[method]+=int((rr[:,idx].mean(axis=1)>=observed[idx].mean()-1e-12).sum())
    p=(counts+1)/100000
    boot=[]
    for begin in range(0,20000,1000):
        idx=bootstrap_indices[begin:begin+1000]
        boot.append((ranked_unit(X[idx],1)*ranked_unit(Y[idx],1)).sum(axis=1))
    boot=np.vstack(boot);ci=np.nanquantile(boot,[.025,.975],axis=0)
    all22_holm=holm(p)
    sel12=np.concatenate([selected[m] for m in methods]);sel12holm=dict(zip(sel12,holm(p[sel12])))
    for j,c in enumerate(columns):
        row=c|{'endpoint':endpoint,'n_PDO':12,'spearman_rho':observed[j],'ci95_low':ci[0,j],'ci95_high':ci[1,j],'permutation_p_two_sided':p[j],'holm_all22_source_tests':all22_holm[j],'holm_primary_both_methods12':sel12holm.get(j,np.nan),'bootstrap_undefined':int(np.isnan(boot[:,j]).sum())}
        if c['primary_signature']:
            idx=selected[c['method']];row['holm_primary_method6']=holm(p[idx])[np.where(idx==j)[0][0]]
        else:row['holm_primary_method6']=np.nan
        perdrug.append(row)
    for method,idx in selected.items():
        gb=boot[:,idx].mean(axis=1);gci=np.nanquantile(gb,[.025,.975])
        globalrows.append({'endpoint':endpoint,'method':method,'n_PDO':12,'n_drugs':6,'mean_spearman_rho':observed[idx].mean(),'ci95_low':gci[0],'ci95_high':gci[1],'permutation_p_one_sided':(globalcounts[method]+1)/100000,'n_positive_drug_rho':int((observed[idx]>0).sum()),'bootstrap_undefined':int(np.isnan(gb).sum())})
    for omitted in range(12):
        keep=np.arange(12)!=omitted;rr=rho_cols(X[keep],Y[keep])
        for method,idx in selected.items():loorows.append({'endpoint':endpoint,'method':method,'omitted_PDO':donors[omitted],'mean_spearman_rho':rr[idx].mean(),'n_positive_drugs':int((rr[idx]>0).sum())})
    covtable=score.groupby('pdo_id')[['median_n_counts','median_n_genes','n_cells']].first().loc[donors]
    for cov in covtable:
        z=ranked_unit(covtable[cov].to_numpy(),0)[:,None]
        xr=rx-z*(z*rx).sum(axis=0);yr=ry-z*(z*ry).sum(axis=0)
        adjusted=(xr*yr).sum(axis=0)/np.sqrt((xr*xr).sum(axis=0)*(yr*yr).sum(axis=0))
        for j in sel12:
            partialrows.append(columns[j]|{'endpoint':endpoint,'covariate':cov,'partial_spearman_rho':adjusted[j],'score_covariate_rho':float(spearmanr(X[:,j],covtable[cov]).statistic),'response_covariate_rho':float(spearmanr(Y[:,j],covtable[cov]).statistic)})
    for drug in drugs:
        values=yy[drug]
        diagnostic=ns['detect_outliers'](values,name=f'{drug}/{endpoint}',plot=False)
        diagrows.append({'drug':drug,'endpoint':endpoint,'outlier_screen':diagnostic})
        desc.append({'drug':drug,'variable':endpoint,'n':len(values),'mean':values.mean(),'sd':values.std(ddof=1),'median':values.median(),'min':values.min(),'max':values.max(),'missing':int(values.isna().sum()),'n_distinct':values.nunique()})
    print('INFERENCE_COMPLETE',endpoint,flush=True)

result=pd.DataFrame(perdrug);glob=pd.DataFrame(globalrows);loo=pd.DataFrame(loorows);partial=pd.DataFrame(partialrows)
result.to_csv(R/'correlations_all_sources.csv',index=False)
result[result.primary_signature].to_csv(R/'correlations_primary_signatures.csv',index=False)
glob.to_csv(R/'global_validation.csv',index=False);loo.to_csv(R/'leave_one_PDO_out.csv',index=False);partial.to_csv(R/'technical_partial_correlations.csv',index=False)
pd.DataFrame(desc).to_csv(R/'response_descriptives.csv',index=False)
save('assumption_diagnostics.json',{'helper_path':str(helper),'helper_sha256':hashlib.sha256(helper.read_bytes()).hexdigest(),'helper_execution':'Unmodified _array, _clean, detect_outliers AST nodes, plot=False; no Matplotlib dependency installed','independent_unit':'PDO; independent keys from existing identity manifest; no genotype confirmation; not cells','permutation_exchangeability':'Tests no score-response association across PDOs, preserving all drug outcomes together; technical covariates examined, not randomized treatment inference','normality':'Not required for predeclared Spearman/permutation; no Shapiro-driven test switching','flags_do_not_exclude_PDO':True,'endpoint_screens':diagrows})

# Technical cell-number sensitivity; saved scores reused, no new model fitting.
rng=np.random.default_rng(20261107);draws=[]
meta=pd.read_csv(P/'NEW/data/benchmark_candidates/PDAC_Krieger2021/derived_v2/pilot12_metadata.csv')
for source in meta.source_id:
    cells=pd.read_csv(R/'inputs'/source/'cell_scores.csv.gz')
    for sid,f in cells.groupby('signature_id',sort=False):
        f=f[f.eligible];n=len(f)
        for rep in range(10):
            if n<500:continue
            draw=f.iloc[rng.choice(n,500,replace=False)]
            draws.append({'pdo_id':f.pdo_id.iloc[0],'signature_id':sid,'drug':f.drug.iloc[0],'primary_signature':bool(f.primary_signature.iloc[0]),'repeat':rep+1,'ucell_signed':draw.ucell_signed.median(),'bcs':draw.bcs.median()})
sample=pd.DataFrame(draws);sample.to_csv(R/'cell_number_sensitivity_scores.csv',index=False)
stability=[]
for (sid,rep),f in sample.groupby(['signature_id','repeat']):
    baseline=score[score.signature_id==sid].set_index('pdo_id').loc[donors];f=f.set_index('pdo_id').reindex(donors)
    for method in methods:
        good=f[method].notna()&baseline[method].notna()
        stability.append({'signature_id':sid,'drug':baseline.drug.iloc[0],'primary_signature':bool(baseline.primary_signature.iloc[0]),'repeat':rep,'method':method,'n_PDO':int(good.sum()),'rho_to_full':float(spearmanr(f.loc[good,method],baseline.loc[good,method]).statistic) if good.sum()>2 else np.nan})
pd.DataFrame(stability).to_csv(R/'cell_number_rank_stability.csv',index=False)

primary=glob[(glob.method=='ucell_signed')&(glob.endpoint==primary_endpoint_key)].iloc[0]
primaryloo=loo[(loo.method=='ucell_signed')&(loo.endpoint==primary_endpoint_key)]
depth=partial[(partial.method=='ucell_signed')&(partial.endpoint==primary_endpoint_key)].groupby('covariate').partial_spearman_rho.mean().to_dict()
checks={'primary_signatures_all12x6_scored':bool(len(score[score.primary_signature])==72 and score[score.primary_signature][methods].notna().all().all()),'primary_mask_at_least_half_cells_per_PDO_drug':bool((score[score.primary_signature].eligible_fraction>=.5).all()),'mean_rho_positive':bool(primary.mean_spearman_rho>0),'global_p_below_005':bool(primary.permutation_p_one_sided<.05),'bootstrap_lower_positive':bool(primary.ci95_low>0),'at_least_four_drugs_positive':bool(primary.n_positive_drug_rho>=4),'all_leave_one_out_means_positive':bool((primaryloo.mean_spearman_rho>0).all()),'depth_adjusted_mean_positive_n_counts':bool(depth['median_n_counts']>0),'depth_adjusted_mean_positive_n_genes':bool(depth['median_n_genes']>0)}
save('decision.json',{'status':'SUPPORTS_BOUNDED_R3_APPLICATION_WITH_LIMITS' if all(checks.values()) else 'NOT_SUPPORTED_FOR_R3_PREDICTIVE_CLAIM_BY_FROZEN_RULE','checks':checks,'primary_result':primary.to_dict(),'depth_adjusted_mean_rhos':depth,'primary_leave_one_out_mean_range':[primaryloo.mean_spearman_rho.min(),primaryloo.mean_spearman_rho.max()],'no_claim_of_no_biological_effect':True,'scope':'this fixed signature approach on this retrospective PDAC benchmark','scientific_release_changed':False})
joined=score[score.primary_signature].merge(response,on=['pdo_id','drug'],validate='one_to_one');assert len(joined)==72
joined.to_csv(R/'figure_source_72_pairs.csv',index=False)
print(glob.to_string(index=False));print(json.dumps(clean(checks),indent=2))
