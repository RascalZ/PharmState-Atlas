from common import *
from scipy.stats import spearmanr
cfg=json.loads((R/'protocol.json').read_text(encoding='utf-8'));cat=pd.read_csv(R/'contrast_catalog.csv');paths=pd.read_csv(R/'tables/all_pathways.csv.gz',keep_default_na=False);targets=paths[paths.family.eq('real')&paths.omit_PDO.eq('')&paths.pathway.isin(cfg['targets'])]
contribution=[];support=[];corrows=[];universes=cfg['pathways']['universes']
for pid,z in cat.groupby('pair_id',sort=False):
    tables={}
    for a in z.itertuples():
        f=R/'runs'/a.contrast_id/'gene_results.csv.gz'
        if not f.exists():continue
        de=pd.read_csv(f).set_index('gene');tables[(a.study,a.method)]=de
        if a.family!='real':continue
        delta=pd.read_csv(f.parent/'gene_PDO_differences.csv.gz').set_index('gene')
        for b in targets[targets.analysis_id.eq(a.contrast_id)].itertuples():
            names=b.leadingEdge.split(';');sel=de.loc[names];v=delta.loc[names]
            for g,r in sel.iterrows():
                support.append(dict(analysis_id=a.contrast_id,study=a.study,method=a.method,mode=b.mode,pathway=b.pathway,gene=g,logFC=r.logFC,gene_FDR=r.FDR,paired_mean_logCPM=r.paired_mean_logCPM,n_PDO_positive=int(r.n_PDO_positive),n_PDO_detected_both=int(r.n_PDO_detected_both),own_input=bool(r.own_input),all_input=bool(r.pair_input_union),**{p:float(v.loc[g,p]) for p in v.columns}))
            for p in v.columns:
                contribution.append(dict(analysis_id=a.contrast_id,study=a.study,method=a.method,mode=b.mode,pathway=b.pathway,pdo_id=p,n_leading_edge=len(names),n_genes_positive=int((v[p]>0).sum()),mean_selected_gene_difference=float(v[p].mean()),sum_selected_gene_difference=float(v[p].sum()),interpretation='Post-selected descriptive leading-edge contribution, not independent per-PDO pathway inference'))
    for method in ['ucell_signed','bcs']:
        if ('CTRP',method) not in tables or ('PRISM',method) not in tables:continue
        a=tables[('CTRP',method)];b=tables[('PRISM',method)];both=a.index.intersection(b.index)
        for mode in universes:
            gg=both if mode=='full' else both[~(a.loc[both,'pair_input_union'].to_numpy()|b.loc[both,'pair_input_union'].to_numpy())]
            corrows.append(dict(pair_id=pid,family=z.family.iloc[0],method=method,mode=mode,n_common_genes=len(gg),rho_logFC=float(spearmanr(a.loc[gg,'logFC'],b.loc[gg,'logFC']).statistic),rho_rank_statistic=float(spearmanr(a.loc[gg,'rank_statistic'],b.loc[gg,'rank_statistic']).statistic)))
    print('GENE_EVIDENCE',pid,flush=True) if len(corrows)%200==0 else None
sup=pd.DataFrame(support);sup.to_csv(R/'tables/real_leading_edge_gene_PDO_support.csv.gz',index=False);pd.DataFrame(contribution).to_csv(R/'tables/real_selected_leading_edge_PDO_contributions.csv',index=False);pd.DataFrame(corrows).to_csv(R/'tables/all_source_gene_effect_correlations.csv',index=False)
ag=sup.groupby(['study','method','mode','pathway'],as_index=False).agg(n_leading_edge=('gene','size'),n_own_input=('own_input','sum'),n_all_input=('all_input','sum'),n_genes_9plus_PDO_positive=('n_PDO_positive',lambda x:int((x>=9).sum())),n_genes_all12_positive=('n_PDO_positive',lambda x:int((x==12).sum())),median_n_PDO_positive=('n_PDO_positive','median'),minimum_n_PDO_both_detected=('n_PDO_detected_both','min'))
ag.to_csv(R/'tables/real_leading_edge_support_summary.csv',index=False)
overview=sup.groupby(['mode','gene'],as_index=False).agg(n_view_pathway_memberships=('analysis_id','size'),n_distinct_views=('analysis_id','nunique'),min_n_PDO_positive=('n_PDO_positive','min'),max_n_PDO_positive=('n_PDO_positive','max'),min_n_detected_both=('n_PDO_detected_both','min'),any_own_input=('own_input','max'),any_all_input=('all_input','max'))
overview.to_csv(R/'tables/real_leading_edge_gene_overview.csv',index=False)
event('gene_PDO_evidence','completed',['statistical-analysis','pathway-enrichment'],['runs/','tables/all_pathways.csv.gz'],['tables/real_leading_edge_gene_PDO_support.csv.gz','tables/real_selected_leading_edge_PDO_contributions.csv','tables/all_source_gene_effect_correlations.csv','tables/real_leading_edge_support_summary.csv'],'All selected leading-edge genes retained with exact12 PDO effects and input flags; selection dependence explicitly marked. Source gene-pattern correlations include both universes for real and random pairs.')
