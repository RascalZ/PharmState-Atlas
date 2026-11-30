"""Compose the review report from the frozen panel and already computed tables."""
from common import *
import re,shutil
E=pd.read_csv(R/'tables/evidence.csv');A=pd.read_csv(R/'tables/paired_summaries.csv');D=pd.read_csv(R/'tables/donor_effects.csv');L=pd.read_csv(R/'tables/LOO_compact.csv');O=pd.read_csv(R/'tables/prior_overview.csv');Q=pd.read_csv(R/'额外状态候选判定.csv');U=pd.read_csv(R/'metadata/units.csv')
cn={'cycle_program':'周期','EMT_program':'间质样','hypoxia_program':'缺氧','apoptosis_program':'凋亡'};dsname=dict(zip(STUDIES,['PDAC','GBM173','GBM141','HGSC']))
for name in ['donor_technical_background.csv','donor_composition_background.csv']:
 a=pd.read_csv(OLD/'tables'/name);a=a[a.is_main&a.signature_id.isin(SIGS)].copy();a['origin']='reused first-round table, no new correlations or tests';a.to_csv(R/'tables'/('reused_'+name),index=False)
shutil.copyfile(OLD/'五套数据分工与资格表.csv',R/'五套数据资格表_首轮原样复用.csv')
def get(ds,sig,pr,mod='M2',method='ucell_signed',v='common_raw4',co='all'):
 a=E[(E.dataset_id==ds)&(E.signature_id==sig)&(E.program==pr)&(E.model==mod)&(E.method==method)&(E.version==v)&(E.cohort==co)];assert len(a)==1;return a.iloc[0]
def pair(ds,sig,pr,comp,method='ucell_signed',model=None):
 a=A[(A.dataset_id==ds)&(A.signature_id==sig)&(A.program==pr)&(A.comparison==comp)&(A.method==method)]
 if model is not None:a=a[a.B_model==model]
 assert len(a)==1;return a.iloc[0]
def ff(x,k=4):return 'NA' if not np.isfinite(x) else f'{x:.{k}f}'
def interval(x):return 'NA（仅描述）' if not np.isfinite(x.CI95_low) else f'[{ff(x.CI95_low)}, {ff(x.CI95_high)}]'
def nunit(x):return f'{int(x.n_eligible_donors)} / {int(x.n_eligible_units)}'
def lget(ds,sig,pr,mod='M2',method='ucell_signed'):
 a=L[(L.dataset_id==ds)&(L.signature_id==sig)&(L.program==pr)&(L.model==mod)&(L.method==method)&(L.version==VERSIONS[0])&(L.cohort=='all')];assert len(a)==1;return a.iloc[0]
entries=[
 ('E001','本轮冻结方案','protocol.json','models; support; statistics; families; frozen inputs'),
 ('E002','首轮完整主面板','既有六药四状态总览.csv','dataset_id, signature_id, method, program, mean_S_minus_R, n_eligible_donors, new_family_BH_q, alternative sources'),
 ('E003','本轮完整条件关联','完整条件关联证据表.csv','dataset_id,signature_id,method,cohort,version,program,model; effect,denominators,CI,p,q'),
 ('E004','同单位及供者配对对照','同单位供者配对对照.csv','comparison, pair_id; A/B_common_mean, delta, common denominators and paired CI'),
 ('E005','共同支持资格','条件比较资格与支持表.csv','plan_id,status,reason,complete/support S/R counts, interval, mixed bins, design diagnostics'),
 ('E006','候选判定','额外状态候选判定.csv','all nine rows; classification and exact failure reasons'),
 ('E007','逐供者留一汇总','tables/LOO_compact.csv','all_loo_same_sign, loo_mean_min/max; key columns'),
 ('E008','数值与来源审计','checks/numerical_audit.json','hash counts, row counts, independent fixtures, equal weights, families and diagnostics'),
 ('E009','本轮单位分工','metadata/units.csv','dataset_id, donor_id, unit_id, input_file, stratum, condition_detail, model, scale'),
 ('E010','原资格表','五套数据资格表_首轮原样复用.csv','five-study scope, identities, permitted uses and limits'),
 ('E011','原技术背景','tables/reused_donor_technical_background.csv','feature=log1p_UMI or n_genes; mean_unit_rho and mean_unit_S_minus_R'),
 ('E012','原组成背景','tables/reused_donor_composition_background.csv','author_cell_type,label,mean_unit_fraction,n_units'),
 ('E013','首轮原候选判定',str(OLD/'tables/all24_observation_qualification.csv'),'all 24 candidates, original status'),
 ('E014','本轮执行交接',str(B/'progress/cross_cancer_state_refinement_handoff_20261110/执行指令_交给1110-1.md'),'task scope, thresholds, candidate and stop rules'),
]
sources=[]
for eid,title,path,loc in entries:
 p=Path(path);p=p if p.is_absolute() else R/p
 sources.append({'evidence_id':eid,'source_type':'other','title':title,'authors':[],'year':2026,'identifiers':{'doi':'','isbn':'','pmcid':'','pmid':'','url':''},'local_path':str(p),'locator':loc,'confidentiality':'internal','sha256':sha(p),'verification':{'source_opened':True,'status':'unverified','verified_by':'','verified_on':''},'agent_check':'read and numerical/locator checked; accountable human verification pending'})
save(R/'metadata/evidence_locations.json',sources)
strict_sources=[]
for s in sources:
 t={k:v for k,v in s.items() if k not in ['local_path','sha256','agent_check']};t['confidentiality']='restricted';t['locator']=s['local_path']+' | '+s['locator'];strict_sources.append(t)
save(R/'source_manifest.json',{'schema_version':'1.0','sources':strict_sources})
claims=[];mapping=[];lines=['# 有限补充分析：结论与下一步','','审阅稿。结果与脚本已由本次执行核对；未登记人工逐条核验或投稿批准。文中的证据编号可在“结论—证据对应表.csv”定位。','']
def c(text,eids,scope='',section='结果',kind='result'):
 cid=f'C{len(claims)+1:03d}';line=text+f' [claim:{cid}] [evidence:{",".join(eids)}]';lines.extend([line,'']);h=hashlib.sha256(' '.join(text.split()).encode()).hexdigest()
 claims.append({'claim_id':cid,'section':section,'claim_kind':kind,'claim_text_sha256':h,'evidence_ids':';'.join(eids),'verification_status':'unverified','uncertainty':'see scope and source table; human verification pending','analysis_intent':'exploratory'})
 es=[s for s in sources if s['evidence_id'] in eids];mapping.append({'claim_id':cid,'主结论':text,'证据ID':';'.join(eids),'实际文件':';'.join(s['local_path'] for s in es),'表列或图':'; '.join(s['evidence_id']+': '+s['locator'] for s in es),'适用范围与限制':scope,'核对状态':'agent checked; human verification pending'})
def heading(t):lines.extend(['## '+t,''])
def table(headers,rows,eids,scope):
 lines.extend(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |'])
 for row in rows:
  text='| '+' | '.join(map(str,row))+' |';cid=f'C{len(claims)+1:03d}';line=text[:-1]+f' [claim:{cid}] [evidence:{",".join(eids)}] |';lines.append(line)
  normalized=re.sub(r'\[(?:claim|evidence):[^\]]+\]','',line);h=hashlib.sha256(' '.join(normalized.split()).encode()).hexdigest();claims.append({'claim_id':cid,'section':'结果表','claim_kind':'numeric','claim_text_sha256':h,'evidence_ids':';'.join(eids),'verification_status':'unverified','uncertainty':scope,'analysis_intent':'exploratory'});es=[s for s in sources if s['evidence_id'] in eids];mapping.append({'claim_id':cid,'主结论':' | '.join(map(str,row)),'证据ID':';'.join(eids),'实际文件':';'.join(s['local_path'] for s in es),'表列或图':'; '.join(s['locator'] for s in es),'适用范围与限制':scope,'核对状态':'agent checked; human verification pending'})
 lines.append('')
c('本轮的结论是：共同周期方向仍是最清楚的主线；PDAC 中存在部分周期条件下保留的其他状态关联，但尚不足以形成跨研究的额外状态发现。本轮 9 个额外状态候选全部暂缓，首轮 24 个候选中 0 个通过全部门槛的结果保持不变。',['E002','E003','E006','E013'],'不是无效结果；HOLD 多数来自共同支持和独立供者不足。')
c('新增模型仅针对固定的 erlotinib（sig-21304，CTRP）、irinotecan（sig-20898，GDSC）和 oxaliplatin（sig-21426，CTRP）。本轮复用原分数、原严格四分位尾部标签及固定程序；每个单位内估计 S−R 差异，再对同一供者的单位等权、对供者等权。正值表示预测 S 组的相应程序表达更高，负值表示更低，不是实际药敏强弱。',['E001','E014'],'看过首轮后定向选择；不是独立验证或全程盲法预注册。',kind='method')
c('本轮可开展条件分析的范围是四项 raw-UMI 研究。PDAC 与 GBM173 承担主要比较，GBM141 和 HGSC 保留小样本描述用途；CRC（GSE120065）是 TPM、每单位 88 个细胞，继续因尺度适配及原数量门槛不满足而暂缓。六药两方法的旧主结果和已有替代来源结果全部保留在总览，不据此重新挑选来源。',['E009','E010','E002'],'五套项目输入不等于五套都可作本轮条件推断。')

heading('目前最稳定识别到的是什么状态？')
c('最稳定的是所选三条主签名的相反周期方向：erlotinib 的预测 S 组周期较低，irinotecan 和 oxaliplatin 较高。首轮两方法在 PDAC 均为 12/12 位供者同向，在 GBM173 均为 7/7，小研究 GBM141 与 HGSC 各为 3/3。这个一致性描述应保留，但不能把它升级为所有药物、所有癌种的共同规律。',['E002','E013'],'固定主签名；既有六药总览仍包含反例。')
c('控制测序深度后，上述方向仍保留。UCell 主分析中，PDAC 三条签名均有 12/12 位供者同向；GBM173 的 erlotinib、irinotecan 各 7/7，oxaliplatin 为 6/6。下表给出 M1 的供者均值和95%区间；q 属于本轮固定 96 槽位技术检查族，不能替代首轮的 q，也不能改写首轮候选判定。',['E003','E001'],'M1 仅在深度有共同覆盖的原标签细胞拟合。')
rows=[]
for ds in STUDIES[:2]:
 for sig,(drug,_) in SIGS.items():
  x=get(ds,sig,PROGRAMS[0],'M1');rows.append([dsname[ds],drug,nunit(x),f'{int(x.n_S)} / {int(x.n_R)}',ff(x.mean_effect),interval(x),ff(x.q)])
table(['研究','固定主签名','供者 / 单位','S / R 细胞','周期 S−R','供者均值区间','技术检查族q'],rows,['E003'],'UCell signed; common_raw4; all; cycle_program; M1。细胞不是独立重复。')
c('六药总览中的不整齐结果也保留：例如 5-FU 的 UCell 周期均值在 PDAC 为正，而在两套 GBM 和 HGSC 为负；HGSC 的 Beyondcell 周期均值则略为正。这是研究与方法间的描述差异，未开展癌种交互或因果比较。不能用“一项显著、另一项不显著”证明癌种不同。',['E002'],'本轮没有对其余三药添加条件模型。')

heading('测序深度、组成及可比细胞筛选分别改变了什么？')
c('先分清三种变化：M0 完整尾部→共同覆盖细胞上的 M0 是筛选变化；同一批细胞的 M0→M1 是加入深度项的变化；同一批 M2 支持细胞的 M1→M2 才是加入周期项的变化。它们均为条件表达关联，不是技术噪声或周期机制的因果拆分。UMI 和检出基因数的首轮供者背景表完整复用，检出基因数没有再加入主模型。',['E001','E004','E011'],'paired_summaries 的 support_selection/depth_on_M2_cells/cycle_increment 分开记录。',kind='method')
rows=[]
for ds in STUDIES:
 for sig,(drug,_) in SIGS.items():
  m0=get(ds,sig,PROGRAMS[0],'M0_full');m1=get(ds,sig,PROGRAMS[0],'M1');m2=get(ds,sig,PROGRAMS[1],'M2');rows.append([dsname[ds],drug,nunit(m0),nunit(m1),nunit(m2)])
table(['研究','主签名','完整 M0：供者/单位','深度 M1：供者/单位','深度＋周期 M2：供者/单位'],rows,['E003','E005'],'UCell/common/all；M2 三个非周期结局的资格一致。不是患者退出研究，而是该条件比较不可估计。')
p1=pair(STUDIES[0],'sig-21426','apoptosis_program','support_selection_M2');p2=pair(STUDIES[0],'sig-21426','apoptosis_program','depth_on_M2_cells');p3=pair(STUDIES[0],'sig-21426','apoptosis_program','cycle_increment')
c(f'例如 PDAC 的 oxaliplatin–凋亡程序，在同一 {p1.n_common_donors:d} 位供者中，完整尾部 M0 的均值为 {ff(p1.A_common_mean)}；筛到 M2 可比较细胞后为 {ff(p1.B_common_mean)}；同细胞加入深度项为 {ff(p2.B_common_mean)}；再加入周期项为 {ff(p3.B_common_mean)}。因此不能把完整样本与调整模型之间的全部差别，都说成周期调整的作用。',['E004'],'严格配对相同单位、供者；细胞筛选与模型项改变分开。')
c('erlotinib 的主要障碍是两组周期分布无法支持条件比较。PDAC 的 UCell 在 12 个单位中有 11 个周期区间完全无共同覆盖，另 1 个共同覆盖后的单侧细胞不足；Beyondcell 的 12 个单位全部无共同周期区间。四项 raw-UMI 研究的共同程序版本中，两方法均无可估计的 erlotinib M2 供者。这说明当前数据无法可靠回答“周期相近时还有什么”，不能记作零效应。',['E005','E003'],'只指 common_raw4 的 M2；不抹去完整样本的周期方向。')
c('在 GBM173 作者标注 malignant 的子集中，周期均值方向仍与全群体相同。UCell 的 erlotinib 配对均值为 −0.2003→−0.1981（7 位供者、19 单位），irinotecan 为 +0.1599→+0.1504（7 位、19 单位）。oxaliplatin 子集只剩 5 位供者、17 单位；在这些相同单位/供者中为 +0.0970→+0.0926，只作描述。不能直接拿全群体 6 位供者的 +0.1043 与子集均值相减，称为纯组成效应。',['E004','E003'],'图3a；子集保持原标签，未重新分组或核准恶性身份。')
c('组成检查有明确缺口：PDAC 尚未完成恶性身份核准；GBM141 的已验收映射缺逐细胞类型；HGSC 已是作者癌细胞子集。因此本轮不能证明同一类恶性细胞在各癌种中都呈现这些关联。GBM173 是外植体培养 PDE，GBM141 是两周悬浮 GBO，培养体系和临床/培养背景差异也限制癌种解释。',['E009','E010','E012'],'未新建细胞分类器；各研究按既有层与供者定义处理。')

heading('周期相近时，另外三种状态还剩下什么？')
c('PDAC 的 oxaliplatin 主签名保留了一个可描述的组合：在可比较细胞中同时加入深度和周期项后，预测 S 组的间质样、缺氧和凋亡程序仍较低。UCell 主 M2 均为 11 位供者、11 单位，S/R 为 5661/3412 个细胞；三项均有 11/11 位供者负向。下表区间为95%供者均值区间，q属于固定36槽位主M2族。它是已查看 PDAC 中的局部证据，不足以命名为跨癌种的新状态组合或药物机制。',['E003','E006'],'固定36槽位族内的 PDAC 结果；不外推真实药敏。')
rows=[]
for pr in PROGRAMS[1:]:
 x=get(STUDIES[0],'sig-21426',pr);l=lget(STUDIES[0],'sig-21426',pr);rows.append([cn[pr],ff(x.mean_effect),interval(x),ff(x.q,5),f'[{ff(l.loo_mean_min)}, {ff(l.loo_mean_max)}]'])
table(['程序','PDAC 条件差','供者均值区间','主M2族q','留一供者均值范围'],rows,['E003','E007'],'oxaliplatin/common/all/M2；区间为供者均值区间，留一范围是敏感性范围。')
vals=[get(STUDIES[0],'sig-21426',pr,v=VERSIONS[1]).mean_effect for pr in PROGRAMS[1:]]
c(f'PDAC 的这三个方向在 Beyondcell 中也保留；删去全部既定药物签名输入后，UCell 缩减程序的条件差依次为 {ff(vals[0])}、{ff(vals[1])}、{ff(vals[2])}，仍为负，仍是同一 11 位供者。效应普遍向零移动，但缩减程序改变了目标基因集合和支持细胞，不能解释成“药物机制被去掉了多少”，也不能当成独立样本复现。',['E003','E004'],'图3b与去输入敏感性；UCell/common_remove_all11；Beyondcell另有12供者，不能直接混为一组。')
c('跨研究证据仍不足：oxaliplatin 的 GBM173 M2 在 UCell 只剩 4 位供者、13 单位，Beyondcell 只剩 3 位供者、10 单位，三个程序的均值均为负，但不计算推断区间或 P/q。GBM141 和 HGSC 的 UCell M2 各仅 2 位供者。方向一致值得如实保留，却不满足预先固定的跨研究候选标准。',['E003','E006'],'小样本仅描述，缺失区间不是零效应。')
c('irinotecan 的 PDAC UCell M2 剩 6 位供者；间质样、缺氧和凋亡的 q 分别为 0.4500、1.0000、0.2813，均未达到固定主族门槛。Beyondcell 在 8 位供者中的三项 q 均为 0.046875，提示结论强度依赖分组方法和可比较分母；不能挑较小 q 作为最终结论。GBM173 分别只有 2 位（UCell）和 3 位（Beyondcell）可比较供者。',['E003','E006'],'主方法与比较方法的方向未因此被说成反向机制；两个算法不增加独立患者数。')
c('因此，本轮不是“所有额外关联都消失了”，而是“PDAC 有局部保留，关键跨研究条件比较缺少足够供者”。主 UCell M2 的 36 个固定槽位中只有 6 个可作供者推断，均在 PDAC；其余槽位的实际 P/q 保留为 NA。9 个药物×非周期程序候选均为证据不足，没有符合独立检验候选条件的新增观察。',['E003','E006','E008'],'0/9 不能替代旧0/24；二者问题、范围及分母不同。')

heading('哪些保留，哪些降级，哪些停止？')
c('保留一条后续观察：固定三条主签名在所研究模型中对应相反的周期高低方向，这种方向在深度检查和可完成的作者 malignant 子集检查中延续。它适合作为文章的共同表达状态主线，并在真正独立的数据中检验；目前仍是探索性表达关联。',['E002','E003','E004'],'唯一优先后续观察；不声称旧候选已通过，不另加新的药物或状态。',kind='interpretive')
c('降级到局部证据与完整补充表：PDAC 的 oxaliplatin 非周期组合、irinotecan 的方法依赖，以及小研究中的同向结果。它们帮助界定主线的范围，尚不适合拆成新的跨癌种结果；erlotinib M2 应单列为共同支持不足，不能用它反驳原周期观察。',['E003','E005','E006'],'无合格额外状态候选，未给任一状态附加因果结论。',kind='interpretive')
c('本阶段停止继续扩展额外状态分支：不换阈值、来源或方法来凑供者/显著性，不追加全基因差异、GSEA、随机对照、训练或新队列。这里停止的是本次有限分支的扩展，不是判断这些状态不存在。当前数据也不能将研究差异归因于癌种，更不能推断真实药物敏感性、交叉耐药或联合用药效果。',['E001','E006','E014'],'停止点按本轮授权；没有可信证据证明效应不存在。',kind='interpretive')

heading('文章怎么讲，下一步独立验证需要什么？')
c('现阶段文章宜讲成“相对预测分组与共同周期状态的关联，以及跨研究解释的边界”。它可以完整展示六药四程序、反例与局部保留，但还不能讲成已经建立跨癌种、周期之外的完整状态组合。不同培养体系、缺失的身份/治疗背景以及条件比较供者骤减，都是具体限制；同一批供者更换方法、程序或子集不能替代独立验证。',['E002','E003','E009','E010'],'定向探索；保留关联，不把调整理解为因果校正。',kind='interpretive')
c('未来需要真正独立的 PDAC 与 GBM 供者；PDO、PDE、GBO 分层，并记录肿瘤来源、初治/复发及治疗史、培养基、生长因子、代次和培养时间。应有逐细胞 raw UMI、稳定的细胞—单位—供者映射和作者细胞类型依据，最好同时有独立于同一 RNA 评分的状态测量。若将来要声称药物特异性，还需另行设计药物扰动/实测反应证据；本轮不以拟合实测药敏为目标。',['E009','E010','E014'],'未来数据需求，不表示这些资料已经获得或本轮已经实施。',kind='interpretive')
c('验收数量应看分析后的有效供者，而不是入组总数：原单位需至少 400 个有限评分细胞、原 S/R 各至少 100；共同支持和所需子集后仍须各至少 100。每项拟推断比较至少 6 位独立合格供者仅是现有操作门槛，不是充分功效保证。正式样本量应另按目标精度和外部变异信息设计，不能用这批看过的结果保证显著；不以增加同一患者的区域或培养重复补足人数。',['E001','E014'],'按未来独立方案验收；本轮未计算保证显著的样本量，未下载队列。',kind='method')
c('本轮已交付全部计划比较，包括 18,090 行单位模型记录、774 行研究层汇总及 810 项同单位/供者配对比较；不满足前提的项保留原因与 NA。数值核对包括未改变的源文件/冻结清单、供者等权、固定检验族、旧 M0 重现及跨语言实现核对。实现通过不代表科学发现通过，原 release 科学门禁保持不变。',['E008','E003','E004','E001'],'交付与计算完成；科学候选仍HOLD。')
lines.extend(['相关文件：[完整证据表](完整条件关联证据表.csv)、[关键结果阅读表](关键结果阅读表.csv)、[图表与图注](图表说明与图注.md)、[核对记录](核对记录.md)、[来源对应表](结论—证据对应表.csv)。',''])
(R/'结论与下一步.md').write_text('\n'.join(lines),encoding='utf-8')
for x in claims:x['uncertainty']='not_estimated'
pd.DataFrame(claims).to_csv(R/'claims.csv',index=False,encoding='utf-8');pd.DataFrame(mapping).to_csv(R/'结论—证据对应表.csv',index=False,encoding='utf-8-sig')
save(R/'consistency_manifest.json',{'schema_version':'1.0','methods':[{'method_id':'M001','name':'Fixed unit-level spline models with equal-donor summaries; selected after the first round, frozen before new fits','analysis_intent':'exploratory','protocol_status':'post_hoc','outcome_ids':['O001']}],'numeric_facts':[{'fact_id':'N001','concept':'extra-state candidates passing all gates','section':'conclusion','analysis_set':'three signatures x three noncycle programs','value':0,'numerator':0,'denominator':9,'sample_size':None,'unit':'candidate','evidence_ids':['E006']},{'fact_id':'N002','concept':'first-round candidates passing all gates','section':'conclusion','analysis_set':'original six signatures x four programs','value':0,'numerator':0,'denominator':24,'sample_size':None,'unit':'candidate','evidence_ids':['E013']}],'results':[{'result_id':'R001','method_id':'M001','outcome_id':'O001','analysis_intent':'exploratory','sample_size':None,'evidence_ids':['E003','E004','E005','E006'],'reported_sections':['结论与下一步.md']}]})
cm=json.loads((R/'consistency_manifest.json').read_text(encoding='utf-8'))
cm['methods']=[{'method_id':'M001','name':'Depth-conditional cycle contrast; first-round-directed exploration, frozen before new fits','analysis_intent':'exploratory','protocol_status':'post_hoc','outcome_ids':['O001']},{'method_id':'M002','name':'Depth-and-cycle-conditional noncycle contrast; first-round-directed exploration, frozen before new fits','analysis_intent':'exploratory','protocol_status':'post_hoc','outcome_ids':['O002','O003','O004']}]
cm['results']=[]
for x in E[(E.dataset_id.isin(STUDIES[:2]))&(E.cohort=='all')&(E.version==VERSIONS[0])&(E.method==METHODS[0])&(E.n_eligible_donors>0)&(((E.model=='M1')&(E.program==PROGRAMS[0]))|(E.model=='M2'))].itertuples():
 cm['results'].append({'result_id':f'R{len(cm["results"])+1:03d}','method_id':'M001' if x.model=='M1' else 'M002','outcome_id':f'O{PROGRAMS.index(x.program)+1:03d}','analysis_intent':'exploratory','sample_size':int(x.n_eligible_donors),'evidence_ids':['E003'],'reported_sections':['结论与下一步.md | '+ '|'.join([x.dataset_id,x.signature_id,x.program,x.model])]})
save(R/'consistency_manifest.json',cm)
outline='''# 报告骨架与证据

|问题|核心表述|证据|图|
|---|---|---|---|
|共同或不同状态|三主签名的相反周期方向保留，六药不是同一种模式|E002、E013|图1|
|深度、筛选、组成|分开同细胞调整与分析分母变化；作者malignant子集仍保留周期方向但部分小样本|E003、E004、E005|图2、图3a、图S1|
|周期之外的信息|PDAC oxaliplatin三程序局部保留；跨研究供者不足，0/9候选合格|E003、E006、E007|图2、图3b|
|保留与收束|共同周期为主线，局部状态与HOLD为边界；不救回旧0/24|E001—E014|全部完整表|
|独立验证|独立供者、可比培养体系/背景、raw UMI、身份、共同支持后足够两组细胞|E009、E010、E014|无新分析|

所有报告断言绑定claim/evidence编号。源数据与数值由代理核对；人工核验状态明确保留unverified，不宣称投稿就绪。没有使用新文献代替本项目生物学证据。
'''
(R/'报告骨架与证据.md').write_text(outline,encoding='utf-8')
log('report_drafted',primary_skill='scientific-writing',support_skill='scientific-visualization',claim_count=len(claims),evidence_count=len(sources),human_verification='pending; no submission claim',new_analysis=False)
print('DELIVERY_DRAFT',len(claims),'claims;',len(sources),'evidence records')
