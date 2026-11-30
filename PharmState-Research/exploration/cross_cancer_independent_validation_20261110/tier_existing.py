from common import *
E=pd.read_csv(PREV/'tables/evidence.csv');S=pd.read_csv(PREV/'tables/support_preflight.csv');Q=pd.read_csv(PREV/'额外状态候选判定.csv');D=pd.read_csv(PREV/'tables/donor_effects.csv')
before={str(p):sha(p) for p in [PREV/'protocol.json',PREV/'tables/evidence.csv',PREV/'额外状态候选判定.csv',PILOT/'tables/all24_observation_qualification.csv']}
tiers=[]
for row in Q.to_dict('records'):
 sig=row['signature_id'];pr=row['program'];group=E[(E.signature_id==sig)&(E.program==pr)&(E.model=='M2')&(E.cohort=='all')&(E.version=='common_raw4')]
 row.update({'new_interpretive_tier':'局部支持、跨研究同向描述线索' if sig=='sig-21426' else ('方法依赖且跨研究供者不足' if sig=='sig-20898' else '共同支持不足，条件问题不可回答'),'future_priority':'次要独立方向检查；三程序作为一个组合' if sig=='sig-21426' else '完整保留，不升为本轮独立验证主要问题','qualification_unchanged':True,'not_a_reanalysis':'No scores, labels, models, q or original gates changed','all_existing_M2':json.dumps(group[['dataset_id','method','n_eligible_donors','n_eligible_units','mean_effect','donor_min','donor_max','CI95_low','CI95_high','q']].replace({np.nan:None}).to_dict('records'),ensure_ascii=False)})
 tiers.append(row)
pd.DataFrame(tiers).to_csv(R/'现有证据分层.csv',index=False,encoding='utf-8-sig')
a=S[(S.dataset_id=='GSE173278')&(S.cohort=='all')&(S.version=='common_raw4')&(S.program=='EMT_program')].copy()
def stage(x):
 r=str(x.reason)
 if x.status=='eligible_support':return '可比较'
 if not np.isfinite(x.n_original_finite):return '原输入/原资格未通过'
 if 'original_grouping_HOLD' in r:return '原分组门槛未通过'
 if 'complete_case_tail_lt100' in r:return '完整病例某组不足100'
 if 'empty_common_interval' in r:return '深度或周期交集为空'
 if 'supported_tail_lt100' in r:return '交集内某组不足100'
 if 'joint_bin_overlap_insufficient' in r:return '仅附加二维分箱屏障未通过'
 return '其他设计诊断未通过'
a['first_failure_stage']=a.apply(stage,axis=1);a.to_csv(R/'tables/GBM_unit_retention.csv',index=False,encoding='utf-8-sig')
don=[];summary=[]
for (sig,method,donor),g in a.groupby(['signature_id','method','donor_id']):
 z={'signature_id':sig,'drug':SIGS[sig][0],'method':method,'donor_id':donor,'n_planned_units':g.unit_id.nunique()}
 for mod in ['M0','M1','M2']:
  h=g[g.base_model==mod];ok=h[h.status=='eligible_support'];z[mod+'_eligible_units']=len(ok);z[mod+'_unit_ids']=';'.join(ok.unit_id);z[mod+'_reasons']=';'.join(sorted(set(h.loc[h.status!='eligible_support','first_failure_stage'])))
 h=g[g.base_model=='M2'];justbin=h[h.first_failure_stage=='仅附加二维分箱屏障未通过'];z['M2_only_bin_failed_units']=len(justbin);z['M2_only_bin_failed_ids']=';'.join(justbin.unit_id);z['descriptive_upper_bound_without_extra_bin']=bool(z['M2_eligible_units']+len(justbin));z['counterfactual_note']='eligibility-count upper bound only; no refit or changed scientific result';don.append(z)
F=pd.DataFrame(don);F.to_csv(R/'GBM供者去留表.csv',index=False,encoding='utf-8-sig')
for (sig,method),g in F.groupby(['signature_id','method']):
 summary.append({'signature_id':sig,'drug':SIGS[sig][0],'method':method,'original_donors':int((g.M0_eligible_units>0).sum()),'depth_donors':int((g.M1_eligible_units>0).sum()),'depth_cycle_donors':int((g.M2_eligible_units>0).sum()),'upper_bound_without_extra_bin':int(g.descriptive_upper_bound_without_extra_bin.sum()),'only_bin_units':int(g.M2_only_bin_failed_units.sum()),'lost_donors':';'.join(g.loc[(g.M0_eligible_units>0)&(g.M2_eligible_units==0),'donor_id'])})
T=pd.DataFrame(summary);T.to_csv(R/'GBM去留汇总.csv',index=False,encoding='utf-8-sig')
for p,h in before.items():assert sha(p)==h
save(R/'checks/existing_evidence_receipt.json',{'utc':now(),'old_hashes_unchanged':before,'old_24':'0/24 unchanged','old_9':'0/9 unchanged','new_tier_rows':len(tiers),'new_scientific_fits':0,'numeric_gate_audit':{'min_two_sided_signflip_p_n6':2/2**6,'old_family_slots':36,'max_formally_inferential_slots_two_main_studies':18,'best_case_q_lower_bound_for_n6':(2/2**6)*36/18},'new_tiers_are_interpretive_not_retrospective_passes':True})
out=['# 现有结果：简短证据分层','','共同周期方向作为主线保留；奥沙利铂的三个非周期程序作为一个次要待验证组合。旧0/24、0/9以及所有q不变。下列分层说明哪些证据有信息量，不重判旧门槛。','','|层级|现有证据|推进用途|','|---|---|---|','|主线观察|三主签名的相反周期方向；部分深度/组成检查保留|新供者中优先检验固定方向|','|次要线索|奥沙利铂的间质样、缺氧、凋亡低表达在PDAC保留，其他研究有小样本同向描述|作为一个预先写明的次要组合；尚非跨研究成立的发现|','|方法依赖|伊立替康两方法统计支持不同，GBM仅少数供者|完整保留，暂不升为独立验证主要终点|','|不可回答|厄洛替尼周期条件比较共同支持不足|不把它写作零效应或反向证据|','','GBM去留（供者数，不是培养重复）：','','|签名|方法|原分组|深度模型|深度＋周期|仅取消附加分箱的数量上限|','|---|---|---|---|---|---|']
for x in T.itertuples():out.append(f'|{x.drug}|{x.method}|{x.original_donors}|{x.depth_donors}|{x.depth_cycle_donors}|{x.upper_bound_without_extra_bin}|')
out+=['','最后一列仅按已存资格表核对数量，没有重新拟合，也不表示这些单位应改判合格。主方法UCell的供者流失主要已发生在周期交集/每尾100细胞规则处，不能归因于后来附加的分箱检查。','','旧方案同时要求每项敏感性至少6供者，以及两主研究各自校正后显著，属于偏保守的发现筛选。尤其6供者的双侧精确符号翻转最小P=0.03125，旧36槽位中最多18项正式推断，理想q下限仍0.0625；此相容性问题记录为方案局限。未来方案按主要、次要和支持性证据分别解释，不改旧统计来救回结论。','','本次分层没有降低原输入门槛、制造供者、重分标签、增加模型或改变release。']
(R/'现有证据分层说明.md').write_text('\n'.join(out)+'\n',encoding='utf-8')
log('existing_tiering_complete',skill='statistical-analysis',old_results_unchanged=True,new_fits=0,outputs=['现有证据分层.csv','GBM供者去留表.csv','GBM去留汇总.csv','现有证据分层说明.md'])
print(T.to_string(index=False))
