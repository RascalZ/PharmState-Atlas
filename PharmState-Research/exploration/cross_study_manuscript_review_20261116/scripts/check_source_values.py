from __future__ import annotations
import csv,hashlib,json,math
from pathlib import Path
from datetime import datetime,timezone
import pandas as pd
T=Path(__file__).resolve().parents[1]; X=T.parent; P=X/'cross_cancer_state_pilot_20261109'; F=X/'cross_cancer_state_refinement_20261110'; I=X/'cross_cancer_independent_validation_20261110'; C=X/'pdac_oxaliplatin_cooccurrence_20261113'; B=X/'cross_study_results_synthesis_20261116'; S=X/'pdac_predicted_sr_20261105'; R=T.parent.parent
checks=[]
def test(name,condition,detail):
 checks.append({'check':name,'pass':bool(condition),'detail':detail});assert condition,(name,detail)
def near(x,y,tol=0.00006):return math.isclose(float(x),float(y),abs_tol=tol,rel_tol=0)
def row(df,**filters):
 z=df
 for key,val in filters.items():z=z[z[key]==val]
 assert len(z)==1,(filters,len(z))
 return z.iloc[0]
def hashfile(p):return hashlib.sha256(p.read_bytes()).hexdigest()
e=pd.read_csv(T/'sources/previous_evidence_164.csv').fillna('');assert len(e)==164
ledger=[]
for fn in e['实际来源文件'].unique():
 p=Path(fn);raw=p.read_bytes()
 if p.suffix.lower()=='.csv':
  with p.open(encoding='utf-8-sig',newline='') as f:
   reader=csv.reader(f);header=next(reader);n=sum(1 for _ in reader)
  detail=f'CSV完整读取，{n}条数据行，{len(header)}列'
 elif p.suffix.lower()=='.json':
  o=json.loads(raw.decode('utf-8-sig'));detail=f'JSON完整解析，类型{type(o).__name__}'
 else:detail='文件完整读取'
 ledger.append({'source_path':str(p),'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest(),'evidence_ids':'|'.join(e.loc[e['实际来源文件']==fn,'证据ID']),'AI_scope':detail,'human_verification':'pending'})
with (T/'sources/实际来源文件哈希与读取.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=ledger[0].keys());w.writeheader();w.writerows(ledger)
test('old_evidence_all_sources_opened',len(e)==164 and len(ledger)==25,'164来源关联，25个独立来源文件完整读取')

r1=pd.read_csv(B/'tables/R1_数据资格与分母.csv')
expected=[('Krieger2021_PDAC',12,12,46693),('GSE173278',57,10,35395),('GSE141946',8,3,38602),('GSE202263',7,5,5743),('GSE120065',7,4,616),('GSE185214',4,4,9504),('GSE297148',4,4,37829)]
for name,unit,donor,cells in expected:
 z=row(r1,研究=name);test('R1_'+name,(int(z['登记培养或来源单位']),int(z['研究内登记供者']),int(z['登记细胞或核']))==(unit,donor,cells),'登记单位、供者、细胞/核分别核对')
meta=json.loads((I/'metadata/GSE297148_records.json').read_text(encoding='utf-8'))
txt=json.dumps(meta,ensure_ascii=False)
test('R1_0110_histology','Pancreatic Adenocarcinoma, Pancreatic Ductal Adenocarcinoma' in txt and 'HCM-BROD-0110-C25' in txt,'原始GSM复合记录有广义胰腺腺癌与PDAC不同标签')

st=pd.read_csv(S/'summaries/stability_summary.csv')
for drug,rho,j in [('erlotinib',.9345,.6987),('5-fu',.5657,.3429)]:
 z=row(st,drug=drug,kind='method',primary_signature=True);test('method_'+drug,near(z.rho_median,rho) and near(z.S_jaccard_median,j) and z.n_PDO==12,'UCell与Beyondcell的PDO层中位数')
z=row(st,drug='paclitaxel',kind='source',comparison='bcs_PRISM_vs_CTRP');test('source_jaccard',near(z.S_jaccard_median,.1007) and z.n_PDO==12,'固定Beyondcell不同签名来源')
v=pd.read_csv(R/'scoring/signature_validation_20261105/global_validation.csv')
for method,avg,lo,hi,p in [('ucell_signed',.07925407925407925,-.2595303762074224,.3832116788321167,.25412),('bcs',.06526806526806528,-.28351568612604433,.3625304136253041,.29103)]:
 z=row(v,endpoint='proliferation_inhibition_AUC',method=method);test('AUC_'+method,all(near(z[k],x,1e-9) for k,x in [('mean_spearman_rho',avg),('ci95_low',lo),('ci95_high',hi),('permutation_p_one_sided',p)]) and z.n_PDO==12 and z.n_drugs==6,'读取原供者bootstrap与置换结果')
dec=json.loads((X/'pdac_r4_source_matched_controls_20261106/decision.json').read_text(encoding='utf-8'))
test('matched_controls',dec['n_expected_LOO']==48 and [(z['B'],z['n_observed_at_least_real']) for z in dec['controls']]==[(199,4),(199,78)] and dec['minimum_real_n_positive']==7,'4/199、78/199、48 LOO、最弱7/12')
cor=pd.read_csv(X/'pdac_r4_source_matched_controls_20261106/tables/all_source_gene_effect_correlations.csv')
z=row(cor,pair_id='real',method='bcs',mode='full');test('source_gene_correlation',near(z.rho_logFC,-.4582614,1e-7) and z.n_common_genes==16249,'固定BCS只换来源，非旧跨方法参照')
nes=pd.read_csv(X/'pdac_r4_source_matched_controls_20261106/tables/real_vs_existing_pathway_checks.csv')
test('NES_reproduction',len(nes)==16 and (nes.NES_abs_difference==0).all() and (nes.new_pair_universe_FDR<.05).sum()==15 and (nes.pooled_family_FDR<.05).sum()==16,'同一批PDO的目标数值与两种校正范围')

pilot=pd.read_csv(P/'跨研究_药物_状态_证据表.csv')
expected_m0={'5-fu':(.017,.058,-.040,-.015),'erlotinib':(-.232,-.243,-.244,-.235),'gemcitabine':(.094,.091,.170,.163),'irinotecan':(.188,.164,.192,.184),'oxaliplatin':(.140,.144,.139,.163),'paclitaxel':(.044,.004,.066,.031)}
for drug,vals in expected_m0.items():
 got=[]
 for ds,method in [('Krieger2021_PDAC','ucell_signed'),('Krieger2021_PDAC','bcs'),('GSE173278','ucell_signed'),('GSE173278','bcs')]:
  z=row(pilot,dataset_id=ds,is_main=True,drug=drug,primary_signature=True,method=method,program='cycle_program',version='common_raw4');got.append(z.mean_S_minus_R)
 test('M0_six_drugs_'+drug,all(near(a,b,.00051) for a,b in zip(got,vals)),'逐一对照4个既有M0单元，非本轮新计算')
old24=pd.read_csv(P/'tables/all24_observation_qualification.csv');old9=pd.read_csv(F/'额外状态候选判定.csv')
test('frozen_candidates_0_24_0_9',len(old24)==24 and old24.classification.eq('exploratory_not_qualified').all() and len(old9)==9 and old9.classification.eq('HOLD_not_qualified').all(),'原资格分类保持')
ref=pd.read_csv(F/'完整条件关联证据表.csv')
for ds,sig,mean,n in [('Krieger2021_PDAC','sig-21304',-.2199,12),('Krieger2021_PDAC','sig-20898',.1776,12),('Krieger2021_PDAC','sig-21426',.1180,12),('GSE173278','sig-21304',-.2003,7),('GSE173278','sig-20898',.1599,7),('GSE173278','sig-21426',.1043,6)]:
 z=row(ref,dataset_id=ds,signature_id=sig,method='ucell_signed',cohort='all',version='common_raw4',program='cycle_program',model='M1');test('M1_'+ds+'_'+sig,near(z.mean_effect,mean) and z.n_eligible_donors==n,'旧深度模型与有效供者')
z=row(ref,dataset_id='GSE173278',signature_id='sig-21304',method='bcs',cohort='all',version='common_raw4',program='cycle_program',model='M1');test('M1_GBM_BCS_erlotinib',z.n_eligible_donors==5 and z.n_negative==5,'BCS 5/10登记，不借用UCell7')
ind=pd.read_csv(I/'results_20261113/主要周期结果_M1.csv')
for sig,method,n,sgn in [('sig-21304','ucell_signed',4,-1),('sig-21304','bcs',4,-1),('sig-20898','ucell_signed',4,1),('sig-20898','bcs',4,1),('sig-21426','ucell_signed',4,1),('sig-21426','bcs',4,1)]:
 z=row(ind,dataset_id='GSE297148',signature_id=sig,method=method);test('new_PDAC_'+sig+'_'+method,z.n_donors_with_estimable_effect==n and (z.negative_donors if sgn<0 else z.positive_donors)==4,'各主版本4/4方向')
for sig,method,n in [('sig-21304','ucell_signed',0),('sig-21304','bcs',0),('sig-20898','ucell_signed',3),('sig-20898','bcs',3),('sig-21426','ucell_signed',2),('sig-21426','bcs',1)]:
 z=row(ind,dataset_id='GSE185214',signature_id=sig,method=method);test('new_GBM_'+sig+'_'+method,z.n_donors_with_estimable_effect==n and (n==0 or z.positive_donors==n),'GBM实际可估计分母与方向')
z=pd.read_csv(I/'results_20261113/供者级效应明细.csv');z=z[(z.donor_id.str.contains('CSHL-0073'))&(z.signature_id=='sig-21426')&(z.method=='ucell_signed')&(z.model=='M1')&(z.program=='cycle_program')&(z.cohort=='all')];a=row(z,version='common_raw4');b=row(z,version='common_raw4_remove_all11');test('new_PDAC_0073_version',near(a.donor_mean_effect,.002304,1e-6) and near(b.donor_mean_effect,-.003367,1e-6),'主版接近零，去输入版翻向')
non=pd.read_csv(I/'results_20261113/奥沙利铂非周期结果_M2.csv')
test('new_GBM_noncycle_HOLD',(non[non.dataset_id=='GSE185214'].n_donors_with_estimable_effect==0).all(),'两方法三程序各0/4')
test('new_PDAC_noncycle',(non[non.dataset_id=='GSE297148'].n_donors_with_estimable_effect==4).all() and (non[non.dataset_id=='GSE297148'].negative_donors==4).all(),'两方法三程序各4/4负')

obs=pd.read_csv(C/'results/研究内供者等权共现汇总.csv')
for ds,method,n,s,r in [('Krieger2021_PDAC','ucell_signed',11,.1293,.0115),('Krieger2021_PDAC','bcs',12,.1279,.0125),('GSE297148','ucell_signed',4,.1041,.0320),('GSE297148','bcs',4,.1173,.0236)]:
 z=row(obs,dataset_id=ds,method=method,variant='fixed_full',event='joint_low');test('cooccurrence_observed_'+ds+'_'+method,z.raw_estimable_donors==n and near(z.mean_S_fraction,s) and near(z.mean_R_fraction,r),'各研究独立、原始比例供者等权')
binary=pd.read_csv(B/'tables/共现二元模型_64项逐供者结果及诊断.csv');counts=binary.fit_status.value_counts().to_dict()
test('binary_64',len(binary)==64 and counts=={'ESTIMABLE':54,'HOLD_PRIOR_ZERO_EVENT':8,'HOLD_PRIOR_SUPPORT':2},'64位置不是64患者')
good=binary[binary.fit_status=='ESTIMABLE'];test('binary_sign_and_sparse',((good.conditional_M2>0)==(good.standardized_difference>0)).all() and ((good.n_event_S==1)|(good.n_event_R==1)).sum()==9,'54项同号；9项单组只有1个事件')
for method,val in [('ucell_signed',-.0054226244),('bcs',.0381575009)]:
 z=row(binary,unit_id='p100',method=method,variant='fixed_full');test('p100_'+method,near(z.standardized_difference,val,1e-8),'p100同供者方法差异')
z=pd.read_csv(C/'results/固定集合重叠汇总.csv')
for a,b,n in [('EMT_program','hypoxia_program',16),('EMT_program','apoptosis_program',18),('hypoxia_program','apoptosis_program',15),('all_three','intersection',5)]:
 q=row(z,set_a=a,set_b=b);test('gene_overlap_'+a+'_'+b,q.n_intersection==n,'固定集合交集')

out={'utc':datetime.now(timezone.utc).isoformat(),'status':'ALL_EXECUTED_STATIC_CHECKS_PASS','n_checks':len(checks),'checks':checks,'scope':'既有表值、路径、记录数和原规则核对；未拟合模型/重算效应或统计推断','human_scientific_review':'pending'}
(T/'checks/source_values_audit.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print('STATIC_VALUE_CHECKS',len(checks),'passed; source_files_read',len(ledger),'evidence_records',len(e))
