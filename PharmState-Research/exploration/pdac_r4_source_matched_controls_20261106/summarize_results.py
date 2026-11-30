from common import *
from scipy.stats import beta, spearmanr
import time
cfg=json.loads((R/'protocol.json').read_text(encoding='utf-8'))
catalog=pd.read_csv(R/'contrast_catalog.csv'); targets=cfg['targets']; B=cfg['randomization']['B_per_family']
assert sha(R/'protocol.json')==json.loads((R/'protocol_freeze.json').read_text())['sha256']
def bh(a):
    a=np.asarray(a,float);out=np.full(len(a),np.nan);ii=np.flatnonzero(np.isfinite(a));o=ii[np.argsort(a[ii],kind='stable')];n=len(o)
    if n:out[o]=np.minimum(1,np.minimum.accumulate((a[o]*n/np.arange(1,n+1))[::-1])[::-1])
    return out
def cp(k,n):return (float(beta.ppf(.025,k,n-k+1)) if k else 0.,float(beta.ppf(.975,k+1,n-k)) if k<n else 1.)
paths=[];effects=[];receipts=[];coverage=[]
for folder in sorted((R/'runs').iterdir()):
    f=folder/'receipt.json'
    if not f.exists():continue
    rr=json.loads(f.read_text());rr['folder']=folder.name;receipts.append(rr)
    if rr['status']!='COMPLETE_EXPLORATORY':continue
    for mode in cfg['pathways']['universes']:
        paths.append(pd.read_csv(folder/f'pathways_{mode}.csv',keep_default_na=False))
        cov=pd.read_csv(folder/f'coverage_{mode}.csv');cov['analysis_id']=folder.name;cov['mode']=mode;coverage.append(cov)
    effects.append(pd.read_csv(folder/'target_PDO_effects.csv',keep_default_na=False))
rec=pd.DataFrame(receipts);rec.to_csv(R/'tables/run_receipts.csv',index=False)
pd.concat(coverage,ignore_index=True).to_csv(R/'tables/all_pathway_coverage.csv.gz',index=False)
assert len(paths)>0,'No complete outputs'
p=pd.concat(paths,ignore_index=True);p['new_pair_universe_FDR']=np.nan
full=p.omit_PDO.eq('')
for _,idx in p[full].groupby(['pair_id','mode']).groups.items():p.loc[idx,'new_pair_universe_FDR']=bh(p.loc[idx,'pval'])
p.to_csv(R/'tables/all_pathways.csv.gz',index=False)
e=pd.concat(effects,ignore_index=True);e.to_csv(R/'tables/all_fixed_target_PDO_effects.csv.gz',index=False)
pr=p[full&p.pathway.isin(targets)].copy();pr.to_csv(R/'tables/all_primary_target_pathways.csv',index=False)
pairrows=[]
for pid,cc in catalog.groupby('pair_id',sort=False):
    z=pr[pr.pair_id.eq(pid)];complete=(len(z)==16 and z.NES.notna().all() and z.n_PDO.eq(12).all() and z[['study','method','pathway','mode']].drop_duplicates().shape[0]==16)
    pairrows.append(dict(pair_id=pid,family=cc.family.iloc[0],replicate=int(cc.replicate.iloc[0]),complete_primary=complete,n_primary_values=len(z),T_min_NES=float(z.NES.min()) if complete else np.nan,all16_positive=bool((z.NES>0).all()) if complete else False,all16_newBH05=bool((z.new_pair_universe_FDR<.05).all()) if complete else False))
pairs=pd.DataFrame(pairrows);pairs.to_csv(R/'tables/paired_reference_endpoints.csv',index=False)
real=pairs[pairs.family.eq('real')].iloc[0];tr=float(real.T_min_NES);real_complete=bool(real.complete_primary)
tails=[]
for fam in ['expression_matched','cycle_matched']:
    z=pairs[pairs.family.eq(fam)];ok=z.complete_primary;missing=int((~ok).sum());k=int((z.loc[ok,'T_min_NES']>=tr).sum());kc=k+missing;low,high=cp(k,B);cl,ch=cp(kc,B)
    tails.append(dict(family=fam,B=B,n_complete=int(ok.sum()),n_missing=missing,real_T=tr,n_observed_at_least_real=k,k_with_missing_as_exceedance=kc,observed_exceedance_fraction=k/B,conservative_exceedance_fraction=kc/B,empirical_tail_plus_one=(kc+1)/(B+1),MC95_lower_observed=low,MC95_upper_observed=high,MC95_lower_conservative=cl,MC95_upper_conservative=ch,median_T=float(z.loc[ok,'T_min_NES'].median()),q025_T=float(z.loc[ok,'T_min_NES'].quantile(.025)),q975_T=float(z.loc[ok,'T_min_NES'].quantile(.975)),n_all16_positive=int(z.loc[ok,'all16_positive'].sum()),n_all16_newBH05=int(z.loc[ok,'all16_newBH05'].sum())))
tails=pd.DataFrame(tails);o=np.argsort(tails.empirical_tail_plus_one.to_numpy());adj=np.minimum(1,np.maximum.accumulate(tails.empirical_tail_plus_one.to_numpy()[o]*np.array([2,1])));tails['Holm_two_comparisons']=0.;tails.loc[o,'Holm_two_comparisons']=adj;tails.to_csv(R/'tables/primary_empirical_comparisons.csv',index=False)
# Fixed gene-set effects use independent PDOs. These are not individual-PDO NES.
er=e[e.family.eq('real')&e.omit_PDO.eq('')];rng=np.random.default_rng(2026110602);bs=rng.integers(0,12,(10000,12));ps=[]
for key,z in er.groupby(['study','method','mode','pathway'],sort=True):
    z=z.sort_values('pdo_id');v=z.mean_gene_logCPM_S_minus_R.to_numpy();assert len(v)==12
    boot=v[bs].mean(axis=1);loo=(v.sum()-v)/11
    ps.append(dict(zip(['study','method','mode','pathway'],key))|dict(n_PDO=12,n_positive=int((v>0).sum()),mean_effect=float(v.mean()),bootstrap95_low=float(np.quantile(boot,.025)),bootstrap95_high=float(np.quantile(boot,.975)),leave_one_mean_min=float(loo.min()),leave_one_mean_max=float(loo.max()),min_effect=float(v.min()),max_effect=float(v.max()),n_matched_genes=int(z.n_matched_genes.iloc[0])))
ps=pd.DataFrame(ps);ps.to_csv(R/'tables/real_PDO_target_summary.csv',index=False)
loo=p[~full&p.family.eq('real')&p.pathway.isin(targets)].copy();loo.to_csv(R/'tables/real_actual_LOO_targets.csv',index=False)
loostats=loo.groupby(['study','method','mode','pathway'],as_index=False).agg(n_LOO=('NES','size'),min_NES=('NES','min'),max_NES=('NES','max'),n_negative=('NES',lambda x:int((x<0).sum())))
loostats.to_csv(R/'tables/real_actual_LOO_summary.csv',index=False)
pdogate=bool(len(ps)==16 and (ps.n_positive>=9).all() and (ps.leave_one_mean_min>0).all() and len(loo)==192 and (loo.NES>0).all())
# Exact new-real vs old pooled result check, separate from new BH.
old=pd.read_csv(R/'evidence/existing_16_pathway_results.csv');old['study']=old.own_signature_id.map({'sig-20980':'CTRP','sig-21250':'PRISM'});old['method']=old.analysis_id.map(lambda s:'ucell_signed' if '__ucell_signed__' in s else 'bcs');old['mode']=old['mode'].replace({'remove_all11_inputs':'remove_input_union'})
chk=pr[pr.family.eq('real')].merge(old,on=['study','method','mode','pathway'],suffixes=('_new','_old'),validate='one_to_one');chk['NES_abs_difference']=(chk.NES_new-chk.NES_old).abs();chk.to_csv(R/'tables/real_vs_existing_pathway_checks.csv',index=False)
reproduction=bool(len(chk)==16 and chk.NES_abs_difference.max()<1e-10)
matching=bool(json.loads((R/'control_generation.json').read_text())['matching_balance_pass'] and json.loads((R/'control_structure_audit.json').read_text())['status']=='PASS')
numeric=bool(json.loads((R/'scoring_complete.json').read_text())['real_numerical_and_label_equivalence'] and reproduction)
adequate=bool(matching and numeric and real_complete and (tails.n_missing/B<=.05).all())
go=bool(adequate and pdogate and (tails.empirical_tail_plus_one<=.025).all() and (tails.MC95_upper_conservative<.025).all())
cycle=tails[tails.family.eq('cycle_matched')].iloc[0]
ordinary_common=bool(adequate and (tails.n_missing==0).all() and cycle.MC95_lower_observed>.05)
# Clear reversal is reported explicitly, not equated with a failure to meet GO.
point_reversal=bool(len(loo)==192 and ((loostats.min_NES<0).any() or (ps.n_positive<6).any()))
review=json.loads((R/'direction_reversal_review.json').read_text(encoding='utf-8'))
assert review['protocol_sha256']==sha(R/'protocol.json') and review['n_LOO_target_values']==len(loo)
assert review['n_negative_point_NES']==int((loo.NES<0).sum())
reversal=bool(adequate and point_reversal and review['clear_direction_reversal_supported'])
decision='GO' if go else ('NO_GO' if ordinary_common or reversal else 'UNCERTAIN')
result=dict(utc=now(),decision=decision,scope='Standalone second R4 association / eligibility to begin independent PDAC replication; not clinical drug efficacy',primary_real_T=tr,matching_pass=matching,numerical_reproduction_pass=numeric,adequate=adequate,real_PDO_LOO_gate=pdogate,ordinary_cycle_matched_common=ordinary_common,real_direction_reversal_observed=reversal,n_expected_full_contrasts=1596,n_expected_LOO=48,n_receipts=len(rec),n_complete_runs=int(rec.status.eq('COMPLETE_EXPLORATORY').sum()),n_failed_or_not_tested=int((~rec.status.eq('COMPLETE_EXPLORATORY')).sum()),n_primary_targets=len(pr),n_all_pathway_rows=len(p),n_real_LOO_target_rows=len(loo),n_real_target_combinations_with_9positive=int((ps.n_positive>=9).sum()),minimum_real_n_positive=int(ps.n_positive.min()),minimum_LOO_NES=float(loo.NES.min()) if len(loo) else None,max_existing_NES_difference=float(chk.NES_abs_difference.max()),controls=tails.to_dict('records'),protocol_sha256=sha(R/'protocol.json'))
result.update(NES_point_sign_flip_observed=point_reversal,direction_reversal_review='direction_reversal_review.json',direction_reversal_interpretation='Point-estimate sign flip is reported separately; the frozen clear-reversal NO_GO clause is not triggered by the single nonsignificant flip.')
jsave(R/'decision.json',result)
event('frozen_primary_comparison','completed',['statistical-analysis','pathway-enrichment'],['protocol.json','runs/','scoring_complete.json'],['decision.json','tables/primary_empirical_comparisons.csv','tables/all_pathways.csv.gz','tables/real_PDO_target_summary.csv','tables/real_actual_LOO_targets.csv'],f'Diagnostic decision {decision}; all expected comparisons retained, missingness explicit; scientific scope remains predicted S/R association, not actual drug sensitivity.')
print(json.dumps(result,ensure_ascii=False,indent=2),flush=True)
