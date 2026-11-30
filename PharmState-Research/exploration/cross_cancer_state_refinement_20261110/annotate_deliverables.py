"""Add explicit interpretation and source columns; estimates stay unchanged."""
from common import *
def source(a):
 if 'signature_id' in a:
  a['drug']=a.signature_id.map(lambda s:SIGS[s][0]);a['signature_source']=a.signature_id.map(lambda s:SIGS[s][1])
 return a
for src,dest,level in [('tables/unit_effects.csv','逐单位模型效应.csv','unit'),('tables/donor_effects.csv','逐供者效应.csv','donor'),('tables/support_preflight.csv','条件比较资格与支持表.csv','support')]:
 a=source(pd.read_csv(R/src));a['effect_interval_unit']='not computed at this level'
 for col in ['CI95_low','CI95_high','exact_sign_flip_p','q']:
  if col not in a:a[col]=np.nan
 a['P_q_not_computed_reason']={'unit':'unit model gives coefficient only; no cell P; infer at independent donor level','donor':'one donor is one effect; infer only after independent donor aggregation','support':'pre-outcome support screen; no outcome inference'}[level]
 a['support_details']='条件比较资格与支持表.csv; plan_id or constituent unit_ids'
 a.to_csv(R/dest,index=False,encoding='utf-8-sig')
a=pd.read_csv(R/'tables/evidence.csv');d=pd.read_csv(R/'tables/donor_effects.csv')
ids=d[d.effect.notna()].groupby(KEY).agg(eligible_donor_ids=('donor_id',lambda x:';'.join(x)),eligible_unit_ids=('unit_ids',lambda x:';'.join(x))).reset_index();a=a.merge(ids,on=KEY,how='left',validate='one_to_one')
a['support_details']='join eligible_unit_ids + signature_id/method/cohort/version/program/base_model to 条件比较资格与支持表.csv; exact cell lists support/<unit>_members.csv.gz'
a['P_q_not_computed_reason']=np.where(a.exact_sign_flip_p.notna(),'',np.where(a.family.eq('paired_descriptive'),'paired/descriptive baseline; no new test family',np.where(a.dataset_id.isin(STUDIES[2:]),'small-study role: descriptive only','fewer than 6 eligible independent donors')))
a.to_csv(R/'完整条件关联证据表.csv',index=False,encoding='utf-8-sig')
for kind,dest in [('composition','组成敏感性.csv'),('input_removal','去输入敏感性.csv'),(None,'同单位供者配对对照.csv')]:
 a=pd.read_csv(R/'tables/paired_summaries.csv');a=a if kind is None else a[a.comparison.eq(kind)];a=source(a);a['interval_unit']='paired bootstrap of common independent donors; not random controls';a['support_details']='paired_units.csv and support_preflight.csv; A/B original labels retained'
 a.to_csv(R/dest,index=False,encoding='utf-8-sig')
log('deliverable_columns_annotated',changes='source, independent unit, missing-inference reason, support-table links only',estimates_changed=False)
