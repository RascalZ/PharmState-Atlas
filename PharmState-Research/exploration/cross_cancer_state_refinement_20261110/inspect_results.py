from common import *
E=pd.read_csv(R/'tables/evidence.csv'); A=pd.read_csv(R/'tables/paired_summaries.csv'); S=pd.read_csv(R/'tables/support_preflight.csv')
cols=['dataset_id','drug','program','method','model','n_eligible_donors','n_eligible_units','n_S','n_R','mean_effect','CI95_low','CI95_high','q','direction_support']
main=E[(E.cohort=='all')&(E.version==VERSIONS[0])]
print('MAIN UCell M1/M2:')
print(main[(main.method==METHODS[0])&((main.model=='M2')|((main.model=='M1')&(main.program=='cycle_program')))][cols].round(5).to_string(index=False))
print('PAIRED CYCLE DEPTH / COMPOSITION:')
p=A[(A.program=='cycle_program')&A.comparison.isin(['depth_adjustment_M1','composition'])&(A.B_model=='M1')]
print(p[['dataset_id','signature_id','method','comparison','n_common_donors','n_common_units','A_common_mean','B_common_mean','delta_B_minus_A','delta_CI95_low','delta_CI95_high']].round(5).to_string(index=False))
print('PDAC UCell M2 paired stages:')
p=A[(A.dataset_id==STUDIES[0])&(A.method==METHODS[0])&A.comparison.isin(['support_selection_M2','depth_on_M2_cells','cycle_increment','input_removal'])]
print(p[['signature_id','program','comparison','n_common_donors','A_common_mean','B_common_mean','delta_B_minus_A','delta_CI95_low','delta_CI95_high']].round(5).to_string(index=False))
print('M2 support among original eligible, all common (unique per program counted here EMT):')
a=S[(S.version==VERSIONS[0])&(S.cohort=='all')&(S.base_model=='M2')&(S.program=='EMT_program')&(S.n_original_S>=100)&(S.n_original_R>=100)]
print(a.groupby(['dataset_id','signature_id','method','status','reason'],dropna=False).size().to_string())
print('MODEL / COHORT n ranges:')
print(E[E.model.isin(['M0_full','M1','M2'])].groupby(['dataset_id','cohort','version','model','method']).n_eligible_donors.agg(['min','max']).to_string())
print('CONDITIONALLYSUPPORTED HOLD OUTCOME DIAGNOSTICS')
print(S.reason.value_counts().head(15).to_string())
