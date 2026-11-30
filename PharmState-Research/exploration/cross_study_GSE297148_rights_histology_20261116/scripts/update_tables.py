"""Amend source/wording metadata only; leave all prior results and denominators intact."""
from pathlib import Path
from datetime import datetime,timezone
import csv,json,hashlib

task=(Path(__file__).resolve().parents[4] / 'PharmState-Research/exploration/cross_study_GSE297148_rights_histology_20261116')
old=task.parent/'cross_study_manuscript_review_20261116'
revised=task/'revised'

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

source=old/'tables/Table1_数据资格与研究分母.csv'
before=read(source)
rows=read(revised/'tables/Table1_数据资格与研究分母.csv')
assert rows==before
rec=[r for r in rows if r['研究']=='GSE297148']
assert len(rec)==1
rec[0]['研究模型']='胰腺腺癌相关PDO单核；0110的GDC诊断为腺癌NOS（8140/3）'
rec[0]['界限']='作者保留细胞核；无项目核准的逐核恶性身份；未作基因组同一性鉴定；0110未明确导管亚型；GEO公开处理文件使用及第三方权利按实际对象确认'
write(revised/'tables/Table1_数据资格与研究分母.csv',rows)
changes=[]
for a,b in zip(before,rows):
 for k in a:
  if a[k]!=b[k]:changes.append({'研究':a['研究'],'字段':k,'原值':a[k],'新值':b[k]})
assert {(x['研究'],x['字段']) for x in changes}=={('GSE297148','研究模型'),('GSE297148','界限')}
(task/'checks/table1_scope_check.json').write_text(json.dumps({'utc':datetime.now(timezone.utc).isoformat(),
    'status':'PASS','changed_cells':changes,'all_other_cells_identical':True,
    'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
    'revised_sha256':hashlib.sha256((revised/'tables/Table1_数据资格与研究分母.csv').read_bytes()).hexdigest()},ensure_ascii=False,indent=2),encoding='utf-8')

claims=read(revised/'结论审查与修改表.csv')
assert len(claims)==53
updates={
 'C007':'2026-11-16补充：GDC对应病例primary_diagnosis=Adenocarcinoma, NOS，morphology=8140/3；0110不确认为导管亚型。G01/G08/G09。',
 'C010':'2026-11-16补充：GEO公开，SRA两实验与10个run结构化状态为public；原private/2029出现在Study.name文字，仍与状态矛盾，原因未知。G01/G02/G10/G11。',
 'C048':'2026-11-16研究者决定：奥沙利铂实际共现图留主文；54/8/2位置、p100方法分歧和稀少事件继续完整保留。',
}
for row in claims:row['本次补充审查及决定']=updates.get(row['结论编号'],'原审查结果不变')
write(revised/'结论审查与修改表.csv',claims)
assert set(updates).issubset({r['结论编号'] for r in claims})

amend=[
 {'编号':'U01','关联旧结论':'C007,E007','核实内容':'0110病例级诊断','新证据':'G08: GDC exact case 792ea820-f289-49b9-80f7-e746eddc2922; primary_diagnosis=Adenocarcinoma, NOS; morphology=8140/3','修改与界限':'保留广义胰腺腺癌，不将NOS升级或排除导管亚型','状态':'病例级字段已核对；更细病理未确认'},
 {'编号':'U02','关联旧结论':'C010,E007','核实内容':'SRA study名称文字及结构化状态','新证据':'G10/G11: 2 experiments status=public, 10 runs is_public=true; Study.name仍为private/2029','修改与界限':'更正旧稿把文字当成当前SRA私有状态的表述；文字原因未知','状态':'结构化状态已核对；不声称实际读段已下载'},
 {'编号':'U03','关联旧结论':'C010,E007','核实内容':'四个既用GEO处理文件','新证据':'G01/G02/G04; 4/4无认证HEAD=200，本地SHA与原分析记录一致','修改与界限':'可按公开处理数据引用及二次探索；远端内容未逐字节比较，不授予第三方权利','状态':'公开再用依据已核对；具体权利及作者复核待完成'},
 {'编号':'U04','关联旧结论':'C010,E007','核实内容':'公开处理文件、受控测序和实体材料权利分离','新证据':'G04/G05/G07/G09/G12','修改与界限':'GEO、GDC公开/受控和ATCC实体材料分别适用，禁止笼统合并','状态':'条件已记录；作者核实具体适用范围'},
 {'编号':'U05','关联旧结论':'C043–C050,E135–E152','核实内容':'R4图表位置','新证据':'2026-11-16用户明确决定','修改与界限':'共现实际比例图主文；保留p100分歧、54/8/2及HOLD，模型诊断图补充','状态':'已落实'},
 {'编号':'U06','关联旧结论':'C034–C035,E109–E114,E161','核实内容':'周期结果与原门槛','新证据':'旧结果及预存表，不重新计算','修改与界限':'4/4仅指主版本；0073缩减版变号、旧0/24与0/9不变','状态':'未改变原结果'},
]
write(task/'补充结论审查与修改表.csv',amend)
print('Updated two narrative cells in Table 1 and appended six traceable review amendments.')
