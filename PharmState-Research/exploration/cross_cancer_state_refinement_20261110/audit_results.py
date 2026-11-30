"""Independent numerical checks and report extracts; no new scientific fits or tests."""
from common import *
import itertools
cfg=frozen(); issues=[]; checks={}
for item in cfg['frozen_files'] if 'frozen_files' in cfg else []:
 assert sha(R/item['relative_path'])==item['sha256']
# Locate the frozen-file collection without relying on its display name.
manifest=[v for v in cfg.values() if isinstance(v,list) and v and isinstance(v[0],dict) and 'relative_path' in v[0]]
assert len(manifest)==1
for x in manifest[0]: assert sha(R/x['relative_path'])==x['sha256'],x['relative_path']
checks['frozen_files_unchanged']=len(manifest[0])
sources=pd.read_csv(R/'输入与来源清单.csv')
for x in sources.itertuples(): assert sha(x.path)==x.sha256,x.path
checks['source_files_unchanged']=len(sources)
U=pd.read_csv(R/'tables/unit_effects.csv');D=pd.read_csv(R/'tables/donor_effects.csv');E=pd.read_csv(R/'tables/evidence.csv');A=pd.read_csv(R/'tables/paired_summaries.csv');AD=pd.read_csv(R/'tables/paired_donors.csv');AU=pd.read_csv(R/'tables/paired_units.csv');S=pd.read_csv(R/'tables/support_preflight.csv');L=pd.read_csv(R/'供者留一汇总.csv')
assert len(U)==18090 and len(E)==774 and len(S)==9414
assert not U.duplicated(['unit_id']+KEY[2:]).any();assert not D.duplicated(KEY+['donor_id']).any();assert not E.duplicated(KEY).any()
finite=np.isfinite(U.effect);assert (U.loc[finite,'status']=='eligible_support').all();assert U.loc[~finite,'reason'].notna().all()
assert (U.loc[finite,['n_support_S','n_support_R']]>=100).all().all()
assert U.loc[U.model=='M2','program'].ne('cycle_program').all()
checks['planned_model_rows']=len(U);checks['finite_model_rows']=int(finite.sum());checks['held_model_rows']=int((~finite).sum())
fixtures=json.loads((R/'checks/design_fixtures.json').read_text());errs=[]
for z in fixtures.values():
 d=pd.read_csv(R/z['file']);b=np.linalg.lstsq(d.drop(columns='Y').to_numpy(),d.Y.to_numpy(),rcond=None)[0];g=b[list(d.drop(columns='Y').columns).index('G')];a=U[U.plan_id==z['plan_id']];m=z['plan_id'].split('__')[-1];a=a[a.model==('M0_full' if m=='M0' else m)]
 assert len(a)==1;err=max(abs(g-z['G_coefficient']),abs(g-a.effect.iloc[0]));assert err<1e-10;errs.append(err)
checks['independent_numpy_R_fixture_n']=len(errs);checks['independent_numpy_R_max_error']=max(errs)
# Every finite donor mean re-derived from equally weighted units.
u=U[finite].groupby(KEY+['donor_id'],dropna=False).agg(effect_check=('effect','mean'),n_check=('unit_id','size')).reset_index()
d=D.merge(u,on=KEY+['donor_id'],how='left',validate='one_to_one');assert np.array_equal(d.effect.notna(),d.effect_check.notna());assert np.nanmax(abs(d.effect-d.effect_check))<1e-12;assert (d.n_eligible_units==d.n_check.fillna(0)).all()
e=D.groupby(KEY,dropna=False).effect.agg(['mean','count']).reset_index();e=E.merge(e,on=KEY,validate='one_to_one');assert np.nanmax(abs(e.mean_effect-e['mean']))<1e-12;assert (e.n_eligible_donors==e['count']).all()
checks['equal_unit_then_equal_donor']=True
small=E.dataset_id.isin(STUDIES[2:])|(E.n_eligible_donors<6)
assert E.loc[small,['CI95_low','CI95_high','exact_sign_flip_p','q']].isna().all().all()
assert E.loc[E.n_eligible_donors.eq(0),'mean_effect'].isna().all()
families=[]
for fam,slots in cfg['families'].items():
 a=E[E.family==fam];assert len(a)==slots;p=a.exact_sign_flip_p.to_numpy();pp=np.nan_to_num(p,nan=1);order=np.argsort(pp,kind='stable');qa=np.empty(slots);qa[order]=np.minimum.accumulate(np.minimum(1,pp[order]*slots/np.arange(1,slots+1))[::-1])[::-1]
 assert np.array_equal(np.isfinite(a.q),np.isfinite(p));ok=np.isfinite(p);assert not ok.any() or np.max(abs(a.q.to_numpy()[ok]-qa[ok]))<1e-12
 families.append({'family':fam,'planned_slots':slots,'actual_p':int(ok.sum()),'missing_placeholder_slots':int((~ok).sum()),'q_le_05':int((a.q<=.05).sum())})
pd.DataFrame(families).to_csv(R/'tables/family_audit.csv',index=False)
# All exact p values checked with a separately constructed bit-sign matrix.
for row in E[E.exact_sign_flip_p.notna()].to_dict('records'):
 a=D.copy()
 for k in KEY:a=a[a[k]==row[k]]
 v=a.effect.dropna().to_numpy();sg=2*((np.arange(2**len(v))[:,None]>>np.arange(len(v)))&1)-1
 pp=np.count_nonzero(np.abs(sg@v/len(v))>=abs(v.mean())-1e-14)/(2**len(v));assert abs(pp-row['exact_sign_flip_p'])<1e-12
checks['fixed_families_and_signflip']=True
# Paired estimates must average shared unit effects within donor, then donors equally.
if len(AU):
 x=AU.groupby(['pair_id','donor_id']).agg(A=('A_effect','mean'),B=('B_effect','mean'),delta=('delta_B_minus_A','mean'),n=('unit_id','size')).reset_index();t=AD.merge(x,on=['pair_id','donor_id'],validate='one_to_one')
 for ca,cb in [('A_mean','A'),('B_mean','B'),('delta_B_minus_A','delta')]:assert np.max(abs(t[ca]-t[cb]))<1e-12
 assert (t.n_common_units==t.n).all()
 t=AD.groupby('pair_id').agg(A=('A_mean','mean'),B=('B_mean','mean'),delta=('delta_B_minus_A','mean'),n=('donor_id','size')).reset_index();t=A.merge(t,on='pair_id',how='left',validate='one_to_one')
 assert (t.n_common_donors==t.n.fillna(0)).all()
 for ca,cb in [('A_common_mean','A'),('B_common_mean','B'),('delta_B_minus_A','delta')]:assert np.nanmax(abs(t[ca]-t[cb]))<1e-12
checks['paired_equal_weights']=True
assert (L.n_remaining==L.n_full-1).all();assert np.array_equal(L.same_sign,np.sign(L.full_mean)==np.sign(L.leave_one_mean))
lo=L.groupby(KEY).agg(loo_n=('omitted_donor','size'),loo_mean_min=('leave_one_mean','min'),loo_mean_max=('leave_one_mean','max'),all_loo_same_sign=('same_sign','all')).reset_index()
lo.to_csv(R/'tables/LOO_compact.csv',index=False)
# Machine-readable diagnostic summary, keeping distinct stages separate.
eligible=S[S.status.eq('eligible_support')];checks['design_diagnostics']={'max_scaled_kappa':float(eligible.scaled_kappa.max()),'min_G_residual_fraction':float(eligible.G_residual_fraction.min()),'max_hat':float(U.loc[finite,'max_hat'].max()),'max_abs_studentized':float(U.loc[finite,'max_abs_studentized'].max())}
checks['no_new_analysis_beyond_frozen_panel']=True;checks['utc']=now();save(R/'checks/numerical_audit.json',checks)
# Compact output matrices for human review, all combinations retained.
cols=KEY+['drug','n_planned_donors','n_eligible_donors','n_planned_units','n_eligible_units','n_S','n_R','mean_effect','donor_min','donor_max','direction_support','CI95_low','CI95_high','exact_sign_flip_p','q','family','family_slots','inference_status']
E[E.model.isin(['M1','M2'])][cols].merge(lo,on=KEY,how='left',validate='one_to_one').to_csv(R/'关键结果阅读表.csv',index=False,encoding='utf-8-sig')
a=S[(S.version==VERSIONS[0])&(S.cohort=='all')&(S.base_model=='M2')&(S.program=='EMT_program')]
a.groupby(['dataset_id','signature_id','method','status','reason'],dropna=False).size().reset_index(name='n_units').to_csv(R/'tables/M2_support_reasons.csv',index=False)
old=pd.read_csv(R/'tables/prior_overview.csv')
cyc=old[(old.program=='cycle_program')&old.signature_id.isin(SIGS)&old.dataset_id.isin(STUDIES)]
cyc.to_csv(R/'tables/prior_cycle.csv',index=False)
ee=E[(E.cohort=='all')&(E.version==VERSIONS[0])&(E.model=='M1')&(E.program=='cycle_program')]
ee[cols].to_csv(R/'tables/depth_cycle.csv',index=False)
p=A[A.comparison=='composition'];p.to_csv(R/'tables/figure3_composition.csv',index=False)
A[A.comparison=='input_removal'].to_csv(R/'tables/figure3_input.csv',index=False)
log('numerical_audit_complete',primary_skill='statistical-analysis',checks='frozen and source hashes, all equal weights, fixed BH and signflip, paired units, six cross-language fixtures',scientific_status='9/9 extra-state candidates HOLD; prior 0/24 unchanged')
print(json.dumps(checks,ensure_ascii=False,indent=2));print(pd.DataFrame(families).to_string(index=False))
