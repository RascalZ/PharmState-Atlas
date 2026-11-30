from common import *
import time
cfg=json.loads((R/'protocol.json').read_text(encoding='utf-8'));cat=pd.read_csv(R/'contrast_catalog.csv')
cal=cat[cat.family.eq('real')|cat.replicate.le(2)];assert len(cal)==20
rows=[];pp=[]
for a in cal.itertuples():
    folder=R/'runs'/a.contrast_id;rr=json.loads((folder/'receipt.json').read_text());rows.append(rr)
    assert rr['status']=='COMPLETE_EXPLORATORY',(a.contrast_id,rr)
    assert rr['n_PDO']==12 and rr['n_input_union_native']==4073
    qc=pd.read_csv(folder/'sample_QC.csv');assert len(qc)==24 and (qc.raw_library>0).all() and (qc.TMM>0).all()
    pc=pd.read_csv(folder/'pre_fit_PCA.csv');assert np.isfinite(pc[['PC1','PC2']]).all().all()
    for mode in cfg['pathways']['universes']:
        p=pd.read_csv(folder/f'pathways_{mode}.csv',keep_default_na=False);assert len(p)==50 and np.isfinite(p[['NES','pval']]).all().all();assert p.n_PDO.eq(12).all()
        if a.family=='real':pp.append(p)
old=pd.read_csv(R/'evidence/existing_16_pathway_results.csv');old['study']=old.own_signature_id.map({'sig-20980':'CTRP','sig-21250':'PRISM'});old['method']=old.analysis_id.map(lambda s:'ucell_signed' if '__ucell_signed__' in s else 'bcs');old['mode']=old['mode'].replace({'remove_all11_inputs':'remove_input_union'})
new=pd.concat(pp,ignore_index=True);chk=new[new.pathway.isin(cfg['targets'])].merge(old,on=['study','method','mode','pathway'],suffixes=('_new','_old'),validate='one_to_one');chk['NES_abs_difference']=(chk.NES_new-chk.NES_old).abs();assert len(chk)==16 and chk.NES_abs_difference.max()<1e-10,chk[['study','method','mode','pathway','NES_abs_difference']]
chk.to_csv(R/'tables/calibration_real_pathway_equivalence.csv',index=False)
rr=pd.DataFrame(rows);rr.to_csv(R/'tables/calibration_runs.csv',index=False)
fitsec=rr.loc[~rr.existing_real_DE_reused,'seconds'];elapsed=time.time()-json.loads((R/'execution_start.json').read_text())['epoch'];extension=json.loads((R/'resource_extension.json').read_text(encoding='utf-8')) if (R/'resource_extension.json').exists() else None;hours=extension['new_wall_clock_hours'] if extension else 4;remaining=hours*3600-elapsed;remainingfits=1644-len(rr);estimate=float(fitsec.quantile(.75)*remainingfits/2)
out=dict(utc=now(),status='PASS',n_calibration_runs=20,all12_PDO=True,all50_pathways_tested=True,real_NES_max_difference=float(chk.NES_abs_difference.max()),median_seconds=float(fitsec.median()),q75_seconds=float(fitsec.quantile(.75)),q95_seconds=float(fitsec.quantile(.95)),elapsed_seconds=elapsed,remaining_budget_seconds=remaining,estimated_two_worker_remaining_seconds_q75=estimate,estimated_within_budget=bool(estimate<remaining),timing_interpretation='Calibration q75 extrapolation, not a guarantee; effect values never used to alter B/endpoint/thresholds',run_code_sha256=sha(R/'run_pipeline.R'),protocol_sha256=sha(R/'protocol.json'))
jsave(R/'calibration_check.json',out)
event('end_to_end_calibration','completed',['statistical-analysis','pathway-enrichment'],['runs/','evidence/existing_16_pathway_results.csv'],['calibration_check.json','tables/calibration_runs.csv'],'Checks raw count identity, all12 PDO, design rank, sample QC/PCA, all50 pathway coverage and exact real NES reproduction. Scientific excess signal not judged in calibration.')
print(json.dumps(out,indent=2),flush=True)
