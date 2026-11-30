from pathlib import Path
import os
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];os.chdir(ROOT)
a=pd.read_csv('tables/R3_逐供者周期源数据.csv')
a=a[['dataset_id','donor_id','signature_id','method','donor_effect','status','study_origin']].copy()
a['donor_slot']=a.sort_values('donor_id').groupby(['dataset_id','signature_id','method']).cumcount()
a['n_planned']=a.groupby(['dataset_id','signature_id','method']).donor_id.transform('size')
a['jitter']=((a.donor_slot+1)/(a.n_planned+1)-.5)*.52
a.to_csv('tables/plot_R3_donor_points.csv',index=False)
groups=a.groupby(['dataset_id','signature_id','method'],as_index=False).agg(n_planned=('donor_id','size'),n_estimable=('donor_effect','count'))
groups['n_hold']=groups.n_planned-groups.n_estimable
groups.to_csv('tables/plot_R3_denominators.csv',index=False)
b=pd.read_csv('tables/共现二元模型_64项逐供者结果及诊断.csv')
b=b[b.variant=='fixed_full'].copy()
assert len(b)==32
keep=['dataset_id','unit_id','donor_id','method','variant','n_S','n_R','n_event_S','n_event_R','fraction_S','fraction_R','raw_S_minus_R','conditional_M2','standardized_difference','fit_status']
b[keep].to_csv('tables/plot_R4_full_donors.csv',index=False)
print('PLOT_SOURCE_COMPLETE: 228 cycle points; 36 study/signature/method denominators; 32 full-version cooccurrence positions')
