from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
import sys
from datetime import datetime,timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

TASK=Path(__file__).resolve().parents[1]
EXP=TASK.parent
BASE=EXP.parent
CO=EXP/'pdac_oxaliplatin_cooccurrence_20261113'
REF=EXP/'cross_cancer_state_refinement_20261110'
IND=EXP/'cross_cancer_independent_validation_20261110'


def sha(p:Path)->str:
    h=hashlib.sha256()
    with p.open('rb') as f:
        for z in iter(lambda:f.read(4*1024*1024),b''):h.update(z)
    return h.hexdigest()


def main()->None:
    if (TASK/'protocol.json').exists():raise RuntimeError('Frozen protocol exists; inspect before continuation')
    st=json.loads((TASK/'checks/stage1_receipt.json').read_text(encoding='utf-8'))
    assert st['status']=='STAGE1_EXISTING_EVIDENCE_COMPLETE'
    assert sha(TASK/'stage1/结论与证据对应表_模型前.csv')==st['evidence_csv_sha256']
    assert sha(TASK/'stage1/R1–R4_Results骨架_模型前.md')==st['outline_sha256']
    prior=json.loads((CO/'checks/final_acceptance.json').read_text(encoding='utf-8'))
    assert prior['status']=='PASS_DELIVERY_AND_NUMERIC_CHECKS_ONLY'
    assert prior['protocol_sha256']==sha(CO/'protocol.json')
    units=pd.read_csv(CO/'inputs/units_ascii.csv')
    assert len(units)==16 and units.unit_id.nunique()==16 and units.donor_id.nunique()==16
    events=pd.read_csv(CO/'results/逐供者共现完整表.csv')
    events=events[(events.event=='joint_low')&(events.variant.isin(['fixed_full','exclusive3_remove_all11']))].copy()
    thresholds=pd.read_csv(CO/'results/逐供者分位线与边界表.csv')
    thresholds=thresholds[thresholds.variant.isin(['fixed_full','exclusive3_remove_all11'])].copy()
    assert len(events)==64 and len(thresholds)==192
    assert not events.duplicated(['dataset_id','unit_id','method','variant','event']).any()
    assert not thresholds.duplicated(['dataset_id','unit_id','method','variant','program']).any()
    assert set(events.unit_id)==set(units.unit_id)
    events.sort_values(['dataset_id','unit_id','method','variant'],inplace=True)
    thresholds.sort_values(['dataset_id','unit_id','method','variant','program'],inplace=True)
    events.to_csv(TASK/'inputs/previous_events.csv',index=False,encoding='ascii',float_format='%.17g')
    thresholds.to_csv(TASK/'inputs/previous_thresholds.csv',index=False,encoding='ascii',float_format='%.17g')
    (TASK/'inputs/units_ascii.csv').write_bytes((CO/'inputs/units_ascii.csv').read_bytes())
    for name in ['derived_diagnostic_gene_sets.json','selected_gene_union.txt']:
        (TASK/'inputs'/name).write_bytes((CO/'assets'/name).read_bytes())
    for src,name in [(REF/'support_lib.R','ref_support_lib.R'),(IND/'support_lib.R','ind_support_lib.R')]:
        (TASK/'scripts'/name).write_bytes(src.read_bytes())
    files=[]
    def add(path:Path,role:str,unit:str='')->None:
        assert path.is_file(),str(path)
        files.append({'unit_id':unit,'role':role,'path':str(path),'bytes':path.stat().st_size,'sha256':sha(path)})
    for p,role in [(CO/'protocol.json','cooccurrence_prior_protocol'),(CO/'checks/final_acceptance.json','prior_final_acceptance'),(CO/'results/逐供者共现完整表.csv','prior_validated_events_aggregated'),(CO/'results/逐供者分位线与边界表.csv','prior_validated_thresholds_aggregated'),(CO/'assets/derived_diagnostic_gene_sets.json','fixed_versions'),(CO/'assets/selected_gene_union.txt','selected_gene_axis'),(CO/'scripts/analyze_donors.R','prior_event_defining_code'),(CO/'inputs/units_ascii.csv','prior_unit_roster'),(REF/'support_lib.R','prior_ref_support_code'),(IND/'support_lib.R','prior_ind_support_code'),(BASE/'current_repair_release.json','release'),(BASE/'cohort/eligibility_errata_20261104.json','active_errata')]:add(p,role)
    for u in units.itertuples(index=False):
        uid=u.unit_id;source=REF if u.dataset_id=='Krieger2021_PDAC' else IND
        pdir=CO/'results/per_unit_validated'
        for p,role in [(CO/'inputs'/uid/'normalized_selected.bin','normalized_fixed_gene_matrix'),(CO/'inputs'/uid/'cell_ids.txt','verified_cell_axis'),(CO/'inputs'/uid/'prepare_receipt.json','prior_normalization_receipt'),(source/'inputs'/uid/'cells.csv.gz','prior_labels_covariates_and_programs'),(source/'support'/(uid+'.rds'),'stored_support_and_spline_knots'),(pdir/(uid+'_events.csv'),'validated_prior_event_aggregates'),(pdir/(uid+'_thresholds.csv'),'validated_prior_thresholds'),(pdir/(uid+'_support.csv'),'validated_prior_support_status'),(pdir/(uid+'_receipt.json'),'validated_prior_unit_receipt')]:add(p,role,uid)
        receipt=json.loads((CO/'inputs'/uid/'prepare_receipt.json').read_text(encoding='utf-8'))
        assert receipt['status']=='PASS' and receipt['normalized_selected_sha256']==sha(CO/'inputs'/uid/'normalized_selected.bin')
        print('FROZEN_INPUTS_HASHED',uid,flush=True)
    input_path=TASK/'inputs/binary_source_manifest.json'
    input_path.write_text(json.dumps(files,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    rver=subprocess.run([r'D:\Env\R-4.4.0\bin\Rscript.exe','--version'],capture_output=True,text=True,check=True)
    stage_status=events.status.value_counts().to_dict()
    p={
      'version':'1.0','frozen_utc':datetime.now(timezone.utc).isoformat(),'phase':'after stage1 evidence/outline and before event reconstruction, separation checks or binary model fitting',
      'analysis_type':'post-discovery exploratory robustness check; not prospective or confirmatory',
      'scope':{'studies':{'Krieger2021_PDAC':12,'GSE297148':4},'methods':['ucell_signed','bcs'],'variants':['fixed_full','exclusive3_remove_all11'],'outcome':'joint_low','planned_rows':64,'units':'donor, two studies kept separate','signature':'CTRP sig-21426 oxaliplatin'},
      'stage1_evidence_sha256':st['evidence_csv_sha256'],'stage1_outline_sha256':st['outline_sha256'],
      'frozen_inputs_sha256':{'manifest':sha(input_path),'previous_events':sha(TASK/'inputs/previous_events.csv'),'previous_thresholds':sha(TASK/'inputs/previous_thresholds.csv'),'units':sha(TASK/'inputs/units_ascii.csv'),'derived_gene_sets':sha(TASK/'inputs/derived_diagnostic_gene_sets.json'),'gene_axis':sha(TASK/'inputs/selected_gene_union.txt'),'ref_support_code':sha(TASK/'scripts/ref_support_lib.R'),'ind_support_code':sha(TASK/'scripts/ind_support_lib.R')},
      'event_and_support':'Use only final per_unit_validated results; retain original all-cell common_raw4 sig-21426 M2 support indices, original S/R labels and stored full-cycle/depth spline knots. Reconstruct the existing joint_low indicator from the same normalized gene matrix and each version-specific previously recorded q25; strictly less-than for all three. Existing cell axes, original group counts, each marginal low count/tie count and joint event counts must agree. No new quantile selection.',
      'rounded_threshold_recovery':'If the 15-digit CSV q25 creates an event/tie mismatch, reconstruct the exact original R type-7 value on the identical prior support scores solely to recover serialization precision, require |recovered−saved|<=1e-12 and exact agreement with every stored q25 tie, three marginal S/R low counts and joint counts; record both. If not all match, HOLD affected location; never search or adjust thresholds for significance.',
      'prior_eligibility':'Carry forward previous joint support and zero-event group rule unchanged. HOLD if original event status HOLD or HOLD_conditional, preserving actual S/R event counts, fractions and reasons. Observed zero is not missing, and zero-event exclusion is a conservative frozen reporting rule, not a mathematical impossibility claim.',
      'missing_and_rank':'No imputation or row dropping. For each eligible case require exactly the old cell IDs and support, all finite X/y, both groups and groups >=100 as in old support; require y in {0,1}, same stored spline basis/knots and matrix full QR rank at R tol=1e-7. Any discrepancy HOLD with diagnostic.',
      'separation_diagnosis':{'implementation':'SciPy linprog(method=highs), two linear programs on column-scaled M=diag(2y−1)X; not a call to detectseparation package','complete':'feasibility of M b >= 1 with unbounded b; verify minimum returned margin >=1−1e-7','weak':'if complete infeasible, maximize mean(M b), subject to M b>=0 and -1<=b_j<=1; verify minimum margin>=−1e-8','classify':'weak optimum >1e-7: quasi separation; <=1e-9: no separation within tolerance; between: numerical ambiguity HOLD; any non-optimal/timeout/invalid residual HOLD','solver':'HiGHS; primal and dual tolerance 1e-9; 30s per LP; column max-absolute scaling','fixtures':'Before empirical cases verify deterministic complete, quasi and overlapping no-separation fixtures; failed fixtures mean all binary models HOLD for diagnostics.'},
      'model':{'implementation':'R stats::glm.fit with family=binomial(link=logit), original 8-column X, response 0/1, no interactions, no penalty','control':'glm.control(epsilon=1e-8,maxit=50,trace=FALSE)','run':'one attempt per previously eligible non-separated position, no model search or changed covariates'},
      'diagnostics_and_HOLD':{'prior':'original HOLD and original zero-event rule retained','separation':'complete/quasi/ambiguous or diagnostic failure HOLD','glm':'HOLD on warning, nonconvergence, boundary flag, rank<8, nonfinite coefficient/prediction, observed fitted p<=1e-8 or >=1−1e-8, exact counterfactual p=0/1, column-normalized weighted-design kappa>1e8, or normalized maximum score >1e-6','report':'retain all warnings, solver statuses, tolerances, group and event counts, iteration, probabilities and reasons; fitted p inside 0–1 is not model calibration or scientific validation'},
      'estimand':'For each eligible donor, use the same original support X, set G=1 and then G=0 for every cell, apply fitted logit, average pS−pR across that donor’s original support covariate distribution. This is a standardized model association, not causal or validated probability.',
      'comparison':'Full 64 planned positions include old observed fractions/difference and old linear M2. Paired summary uses only donors with both old linear coefficient and new logit estimate for the same study, method and version; donor-equal mean/range and positive/negative/zero counts, studies never pooled. All HOLD retained separately.',
      'inference':'No new p, q, confidence intervals, resampling, cell-level significance, significance-based selection or biological success threshold. Exact zero means zero estimated effect; HOLD means unavailable.',
      'resources':{'workers':1,'native_threads':1,'wall_budget_hours':4,'solver_limit_seconds_each':30,'task_disk_budget_GiB':4,'checkpoint':'per case; no mutation of old results'},
      'runtime':{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'Rscript':(rver.stdout+' '+rver.stderr).strip(),'platform':platform.platform()},
      'previous_event_status_counts':stage_status,
      'documentation':['https://stat.ethz.ch/R-manual/R-devel/library/stats/html/glm.html','https://stat.ethz.ch/R-manual/R-devel/library/stats/html/family.html','https://docs.scipy.org/doc/scipy/reference/optimize.linprog-highs.html','https://cran.r-project.org/web/packages/detectseparation/refman/detectseparation.html'],
      'stop':'Complete 64 accounted positions and report all failures, Results R1-R4 and figures. No new cohorts, drugs, signatures, pathways, DE/GSEA, training, production, Feishu or other-chat contact.'
    }
    (TASK/'protocol.json').write_text(json.dumps(p,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    h=sha(TASK/'protocol.json')
    text=f'''# 共现二元模型：冻结方案

冻结时间：{p['frozen_utc']}；这是已看过先前结果后的探索性稳健性检查，不是前瞻注册或确认性检验。先完成的证据表、R1–R4骨架和源文件哈希见 `checks/stage1_receipt.json`。本方案在重建细胞事件、分离诊断和二元拟合之前冻结。

## 固定位置和输入

两研究分别为Krieger 12位供者和GSE297148 4位供者；奥沙利铂 CTRP sig-21426；UCell与Beyondcell；`fixed_full` 和 `exclusive3_remove_all11` 两版本；共 **16×2×2=64** 个计划位置。原共现事件 `joint_low` 是三个版本对应程序均严格低于该版本原第25百分位；沿用原预测S/R、原共同支持细胞、原测序深度、完整周期协变量、原样条节点，不重新分组。

旧事件没有逐细胞标签文件：从原规范化固定基因矩阵、原支持索引与每版本保存的原q25重建。需逐项复现旧S/R人数、三个边际低位人数及阈值并列数、联合事件人数。若原CSV的15位表示导致边界差异，只允许用相同原细胞/分数的R type-7计算恢复原q25精度，且保存值与恢复值差≤1e-12、旧边际/并列/联合计数全部精确相符；否则该位置HOLD。不能以新模型结果重选阈值。

旧支持不足和零事件的保守HOLD规则原样继承；零事件原始人数和比例照报，不假装它是缺失值。缺失不补，不能通过删细胞、放宽门槛或降低样条维数挽救模型。

## 单次模型和诊断

每个原合格位置只拟合一次 `glm.fit(..., family=binomial(link="logit"))`，设计矩阵是原 `S/R + ns(log1p UMI,3) + ns(完整周期,3)` 和保存的节点；R `epsilon=1e-8`, `maxit=50`。不添加交互、筛选、惩罚或替换模型。

拟合前查完整性、原细胞数及设计矩阵满秩。用 SciPy HiGHS 线性规划独立检查完全和准分离：先检验有无 `diag(2y−1)Xb >= 1`；如不可行，再在 `-1<=b<=1` 且有符号边际非负的约束下最大化平均有符号边际。求解器不成功、约束残差不合格或目标落在 `1e-9` 至 `1e-7` 的数值模糊区都HOLD；>1e-7为准分离，≤1e-9为该容差内未检出。拟先验证完全分离、准分离和无分离的固定合成样例。两种LP各限30秒。

保留所有警告、迭代数、边界/收敛、秩、拟合概率、加权设计条件数和归一化梯度。任何拟合警告、未收敛、边界、秩不足、非有限结果、观测拟合概率≤1e-8或≥1−1e-8、对照预测达到0或1、按列归一化加权设计条件数>1e8、归一化最大梯度>1e-6，均记HOLD。LP分离、模糊或诊断失败同样HOLD；不事后更改规则。

## 估计和交付

在同一供者原共同支持细胞的协变量分布上，把每个细胞的分组列依次设为S和R，分别计算logit拟合值并求平均差 S−R。它是**标准化模型关联差**，不是因果效应或经过校准的概率。完整表列实际S/R人数及事件比例、原观察差、旧线性M2、新差值、全部诊断和HOLD。

仅在旧线性和新logit均可估计的**相同供者集合**内报告各研究、方法、版本的等权均值、范围和同向人数；另外完整报告全部64个位置和分母变化。新结果不算P/q、置信区间或细胞显著性，不混合两研究。留出结果可能不一致或无法估计的解释。

数值门槛是本次有限任务的预设工程判断，不能代替生物学验证。资源：单工作进程/单线程、4小时墙钟上限、每LP 30秒、任务目录4 GiB；不扩展队列、药物、通路或模型。R 官方 [`glm`](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/glm.html) 和 [`family`](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/family.html) 文档为实现依据；线性规划参考 [SciPy HiGHS](https://docs.scipy.org/doc/scipy/reference/optimize.linprog-highs.html) 与 [CRAN detectseparation 的分离定义](https://cran.r-project.org/web/packages/detectseparation/refman/detectseparation.html)，本轮并未调用后者。

协议SHA-256：`{h}`。
'''
    (TASK/'共现二元模型_冻结方案.md').write_text(text,encoding='utf-8')
    receipt={'utc':p['frozen_utc'],'status':'FROZEN_BEFORE_EVENT_RECONSTRUCTION_AND_NEW_MODELS','protocol_sha256':h,'plan_positions':64,'threshold_rows':192,'source_files_hashed':len(files),'previous_event_status_counts':stage_status,'stage1_completed_before_freeze':st['utc'],'new_event_reconstruction_or_fits_before_freeze':False}
    (TASK/'checks/binary_freeze_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    with (TASK/'activity_log.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps({'event_id':'cross_study_synthesis_20261116_binary_freeze','utc':p['frozen_utc'],'phase':'frozen post-discovery binary-model robustness protocol','inputs':['stage1 evidence and outline','prior cooccurrence validated per-unit outputs, old support and basis'],'outputs':['protocol.json','共现二元模型_冻结方案.md','inputs/binary_source_manifest.json'],'acceptance':{'status':'pending','planned_positions':64,'rules':'as frozen'},'notifications':'local only'},ensure_ascii=False)+'\n')
    print(json.dumps(receipt,ensure_ascii=False,indent=2),flush=True)


if __name__=='__main__':main()
