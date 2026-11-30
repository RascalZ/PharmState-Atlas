"""Package frozen results for review. Reads completed tables; no scoring or inference."""
from pathlib import Path
import json, hashlib, datetime, re
import pandas as pd
import numpy as np

R=Path(__file__).resolve().parent
E=pd.read_csv(R/'tables/evidence_all.csv')
Q=pd.read_csv(R/'五套数据分工与资格表.csv')
S=pd.read_csv(R/'tables/input_removal_sensitivity.csv')
L=pd.read_csv(R/'tables/donor_label_stability.csv')
T=pd.read_csv(R/'tables/donor_technical_background.csv')
SIG=json.loads((R/'assets/drug_signatures.json').read_text(encoding='utf-8'))
studies=['Krieger2021_PDAC','GSE173278','GSE141946','GSE202263']
names={'Krieger2021_PDAC':'PDAC先导','GSE173278':'GBM173初发PDE','GSE141946':'GBM141两周GBO','GSE202263':'HGSC初治来源','GSE120065':'CRC'}
drugs=['5-fu','erlotinib','gemcitabine','irinotecan','oxaliplatin','paclitaxel']
dn={'5-fu':'5-FU','erlotinib':'厄洛替尼','gemcitabine':'吉西他滨','irinotecan':'伊立替康','oxaliplatin':'奥沙利铂','paclitaxel':'紫杉醇'}
programs={'cycle_program':'周期','EMT_program':'间质样','hypoxia_program':'缺氧','apoptosis_program':'凋亡'}
def link(label,file): return f'[{label}](<{(R/file).as_posix()}>)'
def write(file,text): (R/file).write_text(text.strip()+'\n',encoding='utf-8')
def save(file,obj): write(file,json.dumps(obj,ensure_ascii=False,indent=2))
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for x in iter(lambda:f.read(8388608),b''):h.update(x)
    return h.hexdigest()
def row(ds,drug,program='cycle_program',method='ucell_signed',version='common_raw4'):
    x=E[E.is_main&E.primary_signature&(E.dataset_id==ds)&(E.drug==drug)&(E.program==program)&(E.method==method)&(E.version==version)]
    assert len(x)==1
    return x.iloc[0]
def cell(x):
    if not x.n_eligible_donors:return 'HOLD（未检验）'
    return f'{x.mean_S_minus_R:+.3f}；+{x.n_positive}/−{x.n_negative}（n={x.n_eligible_donors}）'

# Transparent descriptive extracts; all source rows and all signatures are retained.
main=E[E.is_main & E.primary_signature & (E.version=='common_raw4')]
main.to_csv(R/'tables/main_panel_all240.csv',index=False,encoding='utf-8-sig')
family=E.groupby(['family','dataset_id'],sort=False).agg(n_finite_p=('exact_sign_flip_p','count'),minimum_q=('new_family_BH_q','min'),n_q_le_005=('new_family_BH_q',lambda x:int((x<=.05).sum()))).reset_index()
family.to_csv(R/'tables/family_reporting_summary.csv',index=False,encoding='utf-8-sig')
summaries=[]
for keys,a in L[L.is_main].groupby(['dataset_id','kind','signature_id','reference_signature_id','method'],dropna=False):
    o=dict(zip(['dataset_id','kind','signature_id','reference_signature_id','method'],keys))
    for col in ['mean_unit_score_rho','mean_unit_S_jaccard','mean_unit_R_jaccard']:
        v=a[col].dropna();o.update({col+'_n_donors':len(v),col+'_median':v.median(),col+'_min':v.min(),col+'_max':v.max()})
    summaries.append(o)
pd.DataFrame(summaries).to_csv(R/'tables/label_stability_descriptive_summary.csv',index=False,encoding='utf-8-sig')
tech=T[T.is_main].groupby(['dataset_id','signature_id','method','feature']).agg(n_donors=('mean_unit_rho','count'),median_unit_averaged_rho=('mean_unit_rho','median'),minimum=('mean_unit_rho','min'),maximum=('mean_unit_rho','max')).reset_index()
tech.to_csv(R/'tables/technical_descriptive_summary.csv',index=False,encoding='utf-8-sig')
ret=[]
for ds in studies+['GSE120065']:
    a=S[S.is_main&(S.dataset_id==ds)];good=a.mean_S_minus_R_common.notna()&a.mean_S_minus_R_no_input.notna()
    same=np.sign(a.loc[good,'mean_S_minus_R_common'])==np.sign(a.loc[good,'mean_S_minus_R_no_input'])
    ret.append({'dataset_id':ds,'planned':len(a),'retained':int(same.sum()),'changed':int((~same).sum()),'unavailable':int((~good).sum())})
pd.DataFrame(ret).to_csv(R/'tables/input_removal_direction_counts.csv',index=False,encoding='utf-8-sig')

outline='''# 报告证据框架

这是首轮交付报告的证据提纲；不替换旧 R1–R4 稿。

|部分|要回答的问题|本轮结论层级|直接证据|图|
|---|---|---|---|---|
|资格与分母|五套输入实际能贡献多少独立供者？|四套贡献受限状态描述；CRC不评分；不同药物分母不同|资格表、unit_plan、原始注释、完整证据表|图1|
|共同与不同状态|固定六药分组对应哪些四程序方向？|周期方向最整齐；其他程序及5-FU、紫杉醇存在研究/方法分歧|全部主面板240行、逐供者7216行、完整1760行|图2、图3|
|方法和背景|共同方向是否等于同一批细胞、药物特异性或癌种差异？|不等于；来源、输入重叠、组成和培养解释仍保留|标签稳定性、去输入版本、技术及组成表、培养来源说明|图3、图4|
|收束|哪些可进入下一分支？|24项均未达到预先固定的完整候选标准；保留描述性模式|全部24项资格、固定检验族汇总、interpretation_rules|完整候选表，不加筛选图|

证据由本轮代理读取及数值核对，尚未由署名研究者逐条完成稿件审阅；不得标记为投稿就绪。
'''
write('报告证据框架.md',outline)

full=['# 四程序主面板完整阅读表','',
      '这是既有完整证据表的重排。U为UCell、B为Beyondcell；数字是供者等权平均S−R，单位为程序平均log1p(CP10k)。+a/−b为正/负供者数，n为实际合格供者数。小样本只描述。四套有可计算值的研究如下；CRC全部HOLD，仍在240行主面板中保留。不同研究效应绝对值不可解释为癌种强弱。', '',
      link('主面板全部240行，含P、区间、q及未检验原因','tables/main_panel_all240.csv'), '']
for p,pname in programs.items():
    full.extend([f'## {pname}相关表达程序','','|药物|方法|'+'|'.join(names[d] for d in studies)+'|','|---|---|'+'---|'*4])
    for drug in drugs:
        for method,short in [('ucell_signed','U'),('bcs','B')]:full.append('|'+dn[drug]+'|'+short+'|'+'|'.join(cell(row(d,drug,p,method)) for d in studies)+'|')
    full.append('')
write('四程序主面板完整阅读表.md','\n'.join(full))

sources={
 'E001':('五套数据分工与资格表.csv','五套资格与分母；辅以metadata/unit_plan.csv和原输入验收'),
 'E002':('protocol.json','固定评分、单位、程序、统计和检验族'),
 'E003':('跨研究_药物_状态_证据表.csv','1760个全部计划比较；effect/n/CI/p/q/原因'),
 'E004':('tables/donor_effects.csv','逐供者效应及单位数'),
 'E005':('tables/all24_observation_qualification.csv','24个主药物×程序完整资格判断'),
 'E006':('tables/donor_label_stability.csv','方法/来源的供者内单位平均rho及S/R Jaccard'),
 'E007':('tables/input_removal_sensitivity.csv','固定标签、程序去输入前后'),
 'E008':('checks/pre_association_coverage.json','原始/共同/去输入程序的基因计数'),
 'E009':('metadata/培养与独立性来源说明.md','培养、来源独立性及未解决背景；外部来源获取限制保留'),
 'E010':('tables/donor_technical_background.csv','供者内单位平均技术相关，仅描述'),
 'E011':('metadata/GBM173_author_composition.csv','登记初发/复发层的作者细胞组成'),
 'E012':('评分适配核对.json','公式、轴、缺失值和程序计算数值核对；含作者进程异常'),
 'E013':('checks.json','12314项数值/范围/保存核对；不是药效验证'),
 'E014':('interpretation_rules.json','状态关联前固定的完整候选标准'),
 'E015':('coverage_decision.json','用户对共同基因及受限解释的确认'),
 'E016':('resource_decision.json','用户允许10小时上限，保留原冻结方案'),
 'E017':('tables/family_reporting_summary.csv','既有p/q的报告性汇总，不重算统计'),
 'E018':('checks/preserved_prior_sources.json','与旧稿来源哈希比对，原结果保存'),
 'E019':('metadata/unit_plan.csv','91个来源/培养单位，主层及背景层与HOLD'),
}
claims=[]
def claim(text,ids,locator,scope='本轮固定研究/签名/程序；探索性表达关联'):
    cid=f'C{len(claims)+1:03d}'
    claims.append({'claim_id':cid,'claim_text_sha256':hashlib.sha256(' '.join(text.split()).encode()).hexdigest(),'evidence_ids':','.join(ids),'actual_files':' | '.join(str(R/sources[x][0]) for x in ids),'table_columns_or_locator':locator,'scope':scope,'verification':'agent_read_and_numerically_checked; human_review_pending','human_verified':False})
    return f'{text} [claim:{cid}] [evidence:{",".join(ids)}]'

out=['# 跨癌种PDO预测分组与表达状态：首轮结论与下一步','',
     '2026-11-09｜首轮阶段性交付，可供研究者审阅。PDAC为已查看的先导，新增比较为状态关联前冻结的受限探索；不是全流程盲法预注册研究。旧R1–R4和原release保留。文末证据标识对应本目录的结论—证据表；尚未替代署名研究者的人工核验。','',
     '## 这轮已经回答到哪一步','',
     claim('现在可以把主线讲成：同一套固定预测分组在不同研究的类器官/外植体培养群体中，反复对应某些共同的表达状态，周期方向最清楚；但细胞标签、部分状态方向和可纳入供者会随方法与签名来源变化。按预先固定的完整筛选标准，24个“六药×四程序”组合中没有合格的新跨研究候选，不能把这些描述性共同观察升级为泛癌药物特异性发现。',['E003','E005','E006','E014'],'is_main；primary_signature；两方法×两个程序版本；classification'),'',
     '大白话说：已经看见“分出来的细胞常处在不同状态”，但还没证明“这个药在这个癌种专门针对这个状态”。本轮完成了从数据资格到完整证据矩阵的第一圈，不再停在单个小样本适配。','',
     '## 五套数据实际贡献了什么','',
     '|数据|登记供者|登记培养/来源单位|登记细胞|主层实际合格供者|本轮用途|','|---|---:|---:|---:|---|---|',
     '|Krieger2021 PDAC|12|12|46,693|六药均12|复用评分及分组，作为已查看先导|',
     '|GSE173278 GBM|10|57|35,395|吉西他滨5；其他五药7|初发第一代PDE为主要新增比较|',
     '|GSE141946 GBM|3|8|38,602|吉西他滨1；5-FU/紫杉醇2；其余3|两周GBO仅做另一研究方向检查|',
     '|GSE202263 HGSC|5|7|5,743|六药均3|初治来源有限扩展|',
     '|GSE120065 CRC|4|7|616|0，HOLD|TPM且每组88细胞，本轮不评分|','',
     claim('上表“登记”包含主层和分层背景，并不等于分析分母。GSE173278初发主层有51个单位、30,847个细胞，8位供者至少有一个单位达到400细胞；最终主签名分组只剩5–7位供者。GSE141946两周主层为4单位、24,565细胞；HGSC初治来源为5单位、4,365细胞，实际只有3单位/3位供者通过。12、57、8、7、7是登记培养/来源单位数，不是相同含义的PDO株数，更不是独立患者数。',['E001','E019'],'main_condition_*；primary_count_eligible_donors；final_main_donors_*；stratum'),'',
     claim('本轮新增处理42个单位：GBM173为29、GBM141为8、HGSC为5；连同复用的12个PDAC单位，共54个单位产生四程序结果。其余37个预先不足或不适配单位保留HOLD记录，没有拼接区域、降低每尾100细胞门槛或用重复培养凑患者。复发、NACT后、8/24周培养层均单列为背景，不进入主要推断。',['E019','E003'],'attempt_scoring；pre_score_hold；is_main；全部10个固定条件层'),'',
     claim('GSE173278是Matrigel与生长因子条件下的PDE外植体培养，GSE141946是另一中心的悬浮GBO；来源资料支持不同队列，未发现共享供者记录，但没有跨院个人身份链接的绝对排除证据。两套GBM可以提供同癌种跨研究的方向检查，不能因GSE编号不同便视为所有条件可比。第一代PDE总体培养范围17–55天，逐单位日龄仍缺；GBO采用两周层，后续时间点不混入。',['E009'],'培养及两套GBM来源说明；原论文方法/本地官方全文；保留检索获取限制','公开来源支持的受限研究独立性；不是基因型身份核验'),'',
     '配图：'+link('图1：资格与实际供者分母','figures/Fig1_eligibility_donors.pdf')+'。所有原始尺度、条件层和逐单位排除理由见'+link('五套资格表','五套数据分工与资格表.csv')+'及'+link('单位计划','metadata/unit_plan.csv')+'。','',
     '## 如何读这些结果','',
     claim('沿用六药、11条原签名、固定主来源与两种方法。UCell有符号评分为主，Beyondcell固定公式为比较；每个来源/培养单位内按严格25%两尾分组。S/R是相对预测标签，高低分不等于实测敏感/耐药；固定分位数也不能解释为患者耐药负担。先计算每单位程序均值S−R，再在同一条件层内等权汇总为一个供者效应。四程序都是表达代理，不是实测周期分期、EMT事件、氧含量或凋亡率。',['E002','E003'],'score；grouping；donor_effect；programs；mean_S_minus_R'),'',
     claim('至少6位合格独立供者的主层才进行供者层推断：20,000次供者bootstrap的95%区间和精确双侧符号翻转P值。小于6位及所有背景层只报告描述性均值、方向、范围和供者点。区间反映供者均值抽样不确定性，不是细胞区间或随机签名对照区间；本轮没有随机对照分析。主UCell与主Beyondcell分别保留120个计划槽位，替代来源200个，去输入版本440个，按各族BH校正；不可检验槽位仅在校正计算中以1占位，实际P、q和区间仍为NA，不作为阴性结果。',['E002','E003'],'inference；multiplicity；family_planned_slots；CI_unit'),'',
     '这一定义故意保守，也意味着有些供者方向很整齐、区间不跨零，但完整检验族的q仍未达0.05。没有在看到结果后缩小检验族。不同研究的原始S−R数值不用于排序癌种关联强弱。','',
     '## 共同观察与分歧：四程序均完整保留','',
     '### 周期方向最整齐，但六药不能合成一句话','',
     '下表每格依次为UCell / Beyondcell的平均S−R；括号内为同该方法均值方向的供者数/该方法实际分母。单位是程序平均log1p(CP10k)，不是倍数变化。','',
     '|固定主签名|PDAC先导|GBM173初发PDE|GBM141两周GBO|HGSC初治来源|','|---|---|---|---|---|']
for drug in drugs:
    cells=[]
    for ds in studies:
        a=row(ds,drug);b=row(ds,drug,method='bcs')
        cells.append(f'{a.mean_S_minus_R:+.3f}（{a.same_as_mean_direction}/{a.n_eligible_donors}） / {b.mean_S_minus_R:+.3f}（{b.same_as_mean_direction}/{b.n_eligible_donors}）')
    out.append('|'+dn[drug]+'|'+'|'.join(cells)+'|')
out+=['',claim('厄洛替尼主签名对应较低周期表达，伊立替康和奥沙利铂主签名对应较高周期表达：两方法在PDAC均12/12、GBM173均7/7同向，GBM141与HGSC各3/3同向。去掉全部药物签名输入后，这三种固定签名在两项主研究中的两方法方向和全部供者同向支持仍保留；去输入程序是缩减定义，不代表原程序的完整复现。',['E003','E007'],'cycle_program；sig-21304/sig-20898/sig-21426；is_main；两方法/两版本'),'',
      claim('以UCell主定义为例，厄洛替尼周期S−R在PDAC为−0.232，95%供者区间[−0.253,−0.213]，q=0.00451；GBM173为−0.244，[−0.275,−0.212]，q=0.05682。伊立替康分别为+0.188，[0.167,0.210]，q=0.00451，以及+0.192，[0.159,0.227]，q=0.05682；奥沙利铂分别为+0.140，[0.117,0.164]，q=0.00451，以及+0.139，[0.106,0.180]，q=0.05682。GBM173三项Beyondcell的q均为0.06944，去输入两方法的q均为0.0625。因此这里是反复出现、值得记住的共同方向，尚未满足本轮完整候选门槛。',['E003'],'primary_signature；cycle_program；两主研究；CI95_low/high；new_family_BH_q'),'',
      claim('吉西他滨周期方向也在四研究中均为正，但其主签名在GBM173仅5位供者、GBM141仅1位，未进入供者层推断。5-FU的方向不同：PDAC两方法均值为正，GBM两研究均值为负，HGSC则UCell为负、Beyondcell接近零且为正；PDAC的UCell仅7/12正向，而Beyondcell为12/12。紫杉醇在四研究的两方法周期均值为正，但PDAC的Beyondcell仅7/12同向、区间跨零；GBM173去输入Beyondcell也仅4/7同向、区间跨零。这些均不能写作稳定的癌种特异差异或药物机制。',['E003','E007'],'cycle_program；sig-21080/sig-21120/sig-20980；n_eligible_donors；donor signs；CI'),'',
      '### 间质样、缺氧、凋亡并非都随周期整齐复制','',
      claim('奥沙利铂主签名的间质样、缺氧和凋亡程序，在四研究、两方法的平均S−R均为负；GBM173三程序两方法均7/7负向，GBM141与HGSC均3/3负向，PDAC除UCell间质样为11/12外均12/12负向。这提供一个同方向的表达组合描述；GBM173的完整校正门槛仍未通过，不能称为三个已验证机制。',['E003'],'sig-21426；common_raw4；EMT/hypoxia/apoptosis；is_main'),'',
      claim('厄洛替尼的缺氧程序在四研究两方法均值均为正，PDAC和GBM173分别为12/12及7/7正向；但HGSC的Beyondcell仅2/3正向。伊立替康的缺氧程序在PDAC及两套GBM为负，而HGSC的UCell均值接近零（−0.001，1/3负向），去输入后转为+0.0019。共同方向的外推并非对每个程序、每个研究都成立。',['E003','E007'],'sig-21304/sig-20898；hypoxia_program；main；common/no_input'),'',
      claim('间质样和凋亡程序更显来源/方法背景：GBM173吉西他滨主签名的间质样S−R，UCell为+0.011（4/5正向），Beyondcell为−0.015（4/5负向）。紫杉醇主签名的间质样与凋亡在两套GBM均值均为负，PDAC两方法均值则为小幅正向且供者方向分散；HGSC的间质样为正、凋亡为小幅负向。5-FU非周期程序也存在方法和供者分歧。完整面板保留这些不整齐结果，没有只展示周期。',['E003'],'sig-21080/sig-20980/sig-21120；common_raw4；EMT/apoptosis/hypoxia'),'',
      '所有六药、四程序、两方法逐格数值见'+link('四程序完整阅读表','四程序主面板完整阅读表.md')+'；主图为'+link('图2：逐供者效应','figures/Fig2_donor_effects.pdf')+'，'+link('图3','figures/Fig3_method_source_sensitivity.pdf')+'保留全部五条替代来源。','',
      '## 为什么共同状态方向不等于稳定细胞标签或药物针对性','',
      claim('以固定Beyondcell、仅把紫杉醇来源由CTRP换为PRISM为例，供者内各单位S群体Jaccard的供者中位数，在PDAC为0.101（12位）、GBM173为0.179（7位）、GBM141为0.169（2位）、HGSC为0.242（3位）。Jaccard=1才是两来源选出完全同一群细胞；这里即使周期方向保留，细胞成员也明显不同。相关系数可在不满足尾部分组的单位计算，其分母与Jaccard可能不同，完整表已分别保留，不能混用。',['E006'],'kind=source；signature_id=sig-21250；reference_signature_id=sig-20980；method=bcs；mean_unit_S_jaccard','固定方法换来源的描述；不是随机对照或临床验证'),'',
      claim('替代来源会改变实际分母和可支持结论。GBM173的吉西他滨GDSC替代签名，UCell可纳入8位供者，其周期为8/8正向、缺氧为8/8负向，两项q=0.04112；而固定CTRP主签名只有5位供者、未推断。本轮完整保留这两项，但不能据此换主来源或宣称主签名通过。没有替代来源的5-FU、伊立替康，来源稳健性保持“未检验”。',['E003','E017'],'alternative_200；GSE173278；sig-20902；q<=0.05；固定primary flag'),'',
      claim('四套raw-UMI输入共同且可唯一匹配的周期/间质样/缺氧/凋亡基因分别为312/327、194/200、190/200、159/161。共同版本中分别有148、59、46、43个基因进入至少一条药物签名；全部移除后剩164、135、144、116个。用户已确认用这些固定清单作首轮方向比较，缩减版本仅作敏感性，不再声称完整代表原程序。',['E008','E015'],'coverage；common_raw4；removed_input；common_raw4_remove_all11'),'',
      claim('固定标签、仅去除程序中的全部药物签名输入后，PDAC、GBM173、GBM141、HGSC分别有86/88、86/88、84/88、83/88个组合保留供者均值符号。每项研究的88来自11签名×2方法×4程序，包含小样本描述；这是方向保留比例，不是显著项比例，也不是通过候选门槛的比例。CRC的88项仍不可计算。去输入减少直接基因重叠，无法排除表达相关基因及整体细胞状态造成的选择效应。',['E007','E002'],'is_main；common/no_input mean sign；全88组合，不按显著性筛选'),'',
      '配图：'+link('图4：输入重叠及可比性限制','figures/Fig4_overlap_comparability.pdf')+'。','',
      '## 组成、技术和培养背景还限制了哪些解释','',
      claim('GSE173278登记初发主层30,847细胞中，原作者注释为malignant的有29,891，immune 613、fibroblast 276、oligodendrocyte 54，另13无该作者标签。这是登记群体组成，不是对本轮所有S/R细胞重新核准恶性。逐供者S/R组成表已保存。HGSC为作者癌细胞子集；PDAC恶性身份未完整核准，GBM141已验收映射缺少逐细胞类型，因而本轮结论以培养群体为边界，不能统一写为纯恶性细胞内效应。',['E009','E011'],'GBM173_primary_firstgen；author_cell_type；各研究身份来源'),'',
      claim('技术背景也并非可忽略。例如GBM173紫杉醇主签名的UCell与log1p UMI，供者内单位平均相关的供者中位数为−0.339，范围[−0.473,−0.114]，可计算相关的供者为8位；Beyondcell为−0.291，范围[−0.433,−0.117]。这与尾部分组实际7位的分母不同，且只是相关描述。本轮没有做技术协变量调整或证明关联由测序深度造成，完整六药与替代来源背景表均保留。',['E010'],'GSE173278；is_main；sig-20980；feature=log1p_UMI；mean_unit_rho','辅助相关可计算单位；不替代主尾部分组效应'),'',
      '多数癌种仅有一项研究；培养模型、时间、取材、平台与癌种相互混杂。GBM141三位供者的临床预处理仍未全部解决，PDAC传代未知，HGSC组织及传代不同。因此“这些研究中的差异”可以描述，“由癌种导致的差异”当前不能识别。','',
      '## 收束：阶段完成，但没有强行挑出新分支','',
      claim('本轮完整矩阵有1,760行：10个条件层×11签名×2方法×4程序×2版本；其中5个主层880行、5个背景层880行。另保存16,016行逐单位效应（含HOLD）和7,216行逐供者效应。按固定主检验族，PDAC的UCell为20/24项q≤0.05、Beyondcell为16/24；GBM173分别0/20和0/20，另各4项因吉西他滨仅5位供者不推断。新GBM主UCell最小q=0.05682，Beyondcell最小q=0.06944；GBM173在去输入检验族中的最小q=0.05288。尚未达标不等于没有生物学关联。',['E003','E004','E017','E019'],'完整行数；family主120/120及no_input440；finite p和q计数'),'',
      claim('冻结的候选规则要求PDAC与GBM173在两方法、共同/去输入两个定义的8个组合都满足供者数、方向、区间和各自完整检验族q要求。24项中0项满足。因此本轮不推荐把任何一项直接升级为独立机制或药物特异性分支；同样不把不达标写成跨癌种没有共同状态。替代来源的两项较低q和小研究方向一致均不用于救回失败的主比较。',['E005','E014','E017'],'all24 classification；n_required_combinations=8；固定primary sources'),'',
      '如果下一轮另行获准，只保留**一条待检验的描述性观察**：固定厄洛替尼、伊立替康、奥沙利铂主签名对应的相反周期方向，能否在更多独立、培养背景可核实的供者中保持。它是共同状态模式的延续检查，不是本轮已过门槛的候选。最少需要补的是可比且足量的独立供者与培养/临床背景，随后仍使用相同主签名、相同程序清单和事先确定的检验范围；现阶段继续加通路、挑来源或反复改阈值不能补齐这些证据。本轮不自动执行这一步。','',
      '## 交付与验收','',
      claim('评分适配的三套12细胞固定核对中，官方UCell与独立公式最大误差4.72×10⁻¹⁶，作者Beyondcell数值输出与项目公式差异为0；程序稀疏计算与直接公式最大误差1.11×10⁻¹⁶。作者参考进程存在已复现的Seurat退出异常，故仅记录数值核对通过，未记为作者脚本正常运行。完整任务评分正常退出。终检12,314项均通过，包括标签门槛、供者汇总、检验族、原矩阵轴/总量和既有来源哈希；这些验收不改变原release的科学HOLD。',['E012','E013','E018'],'score_checks；program_checks；n_checks/n_fail；prior_source hashes'),'',
      '四张图、完整评分/标签路径与哈希、所有HOLD理由、脚本和复跑说明都在本目录；资源及实现偏差留在检查记录。用户允许的10小时是本轮上限，已完成冻结的首轮任务便停止，不为耗满预算增开分析。未做全基因差异、富集、随机对照、留一、训练、生产导入、飞书修改或跨会话派发。','',
      '本报告整理使用项目版statistical-analysis、anndata、get-available-resources、database-lookup、scientific-visualization及scientific-writing；实际调用与验收见技能记录。Scientific Agent Skills软件来源：Kassis T, Agarwal V, He Y, Patel D, Brueckner AM. *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. 2026. [DOI](https://doi.org/10.48550/arXiv.2609.00065)。2026-11-09已核对arXiv v2；此引用仅说明软件来源，不支持生物学结论。']
write('首轮结论与下一步.md','\n'.join(out))
pd.DataFrame(claims).to_csv(R/'结论—证据对应表.csv',index=False,encoding='utf-8-sig')
manifest={'document_type':'local exploratory first-round report','submission_ready':False,'human_review':'pending; never impersonated','evidence':[{'evidence_id':k,'path':str(R/v[0]),'sha256':sha(R/v[0]),'locator':v[1],'verification':'agent_source_read_and_local_checks; not human-certified'} for k,v in sources.items()]}
save('checks/report_evidence_manifest.json',manifest)
print('REPORT_PACKAGED',len(claims),'claims;',len(main),'main-panel rows; no new inference')
