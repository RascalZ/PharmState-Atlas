from common import *
s=pd.read_csv(R/'tables/score_stability.csv');g=pd.read_csv(R/'tables/group_summary.csv')
pair=s.groupby(['pair_id','family','comparison','method'],as_index=False).agg(n_PDO=('pdo_id','nunique'),median_PDO_rho=('rho','median'),minimum_PDO_rho=('rho','min'),maximum_PDO_rho=('rho','max'),median_S_jaccard=('S_jaccard','median'),median_R_jaccard=('R_jaccard','median'))
assert len(pair)==399*4 and pair.n_PDO.eq(12).all();pair.to_csv(R/'tables/all_pair_score_stability_summary.csv',index=False)
summ=[]
for key,z in pair.groupby(['family','comparison','method'],sort=True):
    for metric in ['median_PDO_rho','median_S_jaccard','median_R_jaccard']:
        a=z[metric];summ.append(dict(zip(['family','comparison','method'],key))|dict(metric=metric,n_signature_pairs=len(a),median=float(a.median()),q025=float(a.quantile(.025)),q975=float(a.quantile(.975)),range_description='Distribution over matched signature draws, not a biological confidence interval'))
pd.DataFrame(summ).to_csv(R/'tables/score_reference_distributions.csv',index=False)
g['R_fraction_of_finite']=g.n_R/g.n_finite;g['S_fraction_of_finite']=g.n_S/g.n_finite
g.groupby(['family','study','method'],as_index=False).agg(n_PDO_signature_combinations=('pdo_id','size'),n_groupable=('status',lambda s:int(s.eq('groupable').sum())),min_finite_cells=('n_finite','min'),min_R_cells=('n_R','min'),min_S_cells=('n_S','min'),median_R_fraction=('R_fraction_of_finite','median'),median_S_fraction=('S_fraction_of_finite','median'),median_eligible_fraction=('eligible_fraction','median')).to_csv(R/'tables/group_eligibility_summary.csv',index=False)
g.groupby(['pair_id','family','study','method'],as_index=False).agg(n_PDO=('pdo_id','nunique'),n_positive_cycle_difference=('mean_cycle_S_minus_R',lambda s:int((s>0).sum())),mean_PDO_cycle_difference=('mean_cycle_S_minus_R','mean'),min_PDO_cycle_difference=('mean_cycle_S_minus_R','min'),max_PDO_cycle_difference=('mean_cycle_S_minus_R','max')).to_csv(R/'tables/all_pair_existing_cycle_program_effects.csv',index=False)
event('prespecified_score_secondary_metrics','completed',['statistical-analysis'],['tables/score_stability.csv','tables/group_summary.csv'],['tables/all_pair_score_stability_summary.csv','tables/score_reference_distributions.csv','tables/group_eligibility_summary.csv','tables/all_pair_existing_cycle_program_effects.csv'],'All399 pairs, both methods and all12 PDOs retained. Control-draw quantiles are conditional reference distributions, not confidence intervals over patients; no single-cell significance tests.')
print(pair[pair.family.eq('real')].to_string(index=False),flush=True)
