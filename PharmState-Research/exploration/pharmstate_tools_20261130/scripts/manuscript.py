"""Insert the resource, exploratory method and outcomes into the dated review copy."""
import csv
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

from lxml import etree as ET

TASK = Path(__file__).resolve().parents[1]
REPAIR = TASK.parent.parent
CASE = TASK / "case"
DEST = TASK / "manuscript"
SOURCE = REPAIR / "manuscript/round2_spacing_20261127/作者审定稿.docx"
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def fmt(x):
    return f"{float(x):+.4f}".replace("-", "−")


def interval(row):
    return f"{fmt(row['ci_low'])}至{fmt(row['ci_high'])}"


def text_content(p):
    return "".join(p.itertext(tag=W+"t"))


def set_text(p, text):
    run=ET.SubElement(p,W+"r")
    ET.SubElement(run,W+"t").text=text


def paragraph_before(body, start, text):
    ref=next(p for p in body.findall(W+"p") if text_content(p).startswith(start))
    p=ET.Element(W+"p")
    properties=ET.SubElement(p,W+"pPr")
    ET.SubElement(properties,W+"jc").set(W+"val","left")
    set_text(p,text)
    ref.addprevious(p)


def main():
    DEST.mkdir(exist_ok=True)
    cases=table(CASE/"study_effects.csv")
    estimates={(r["study"],r["model"]):r for r in cases if r["geneset"]=="primary"}
    a=table(CASE/"auc_summary.csv")[0]
    rho=f"{float(a['rho']):.2f}".replace("-","−")
    auc_interval="至".join(f"{float(a[key]):+.2f}".replace("-","−") for key in ("ci_low","ci_high"))
    controls={(r["study"],r["reference"]):r for r in table(TASK/"controls/reference_summary.csv")}
    descriptions={}
    for s in ("krieger","gse294559"):
        prior,adj=[estimates[s,m] for m in ("depth","depth_cycle")]
        descriptions[s]=f"{fmt(prior['mean'])}降至{fmt(adj['mean'])}（95%供者重抽样区间{interval(adj)}）"
    methods=("在Krieger胰腺癌和GSE294559结直肠癌的肿瘤PDO中，我们另做了伊立替康签名的探索性比较。"
             "取Hallmark DNA repair集（人，v2025.1），剔除与签名或164基因周期读数重叠的成员。在每个研究内，取该研究所有培养株均可测的成员，以其平均log1p(CP10k)衡量修复相关基因表达。"
             "在同株的两法共同高、低组中，限定RNA深度和周期读数均可比的细胞或核。在相同观测上分别拟合仅校正深度和同时校正深度、周期的模型，再对供者等权汇总。"
             "以供者为单位重抽样20,000次估计描述性95%区间。Krieger队列内以株为单位，将校正后的表达差与同株伊立替康72小时增殖抑制AUC配对。")
    results=(f"在RNA深度和周期均有足够重叠的培养株中，Krieger胰腺队列有{estimates['krieger','depth']['n_eligible']}/12位、"
             f"结直肠队列有{estimates['gse294559','depth']['n_eligible']}/9位供者可评。加入周期校正后，DNA修复相关表达的高组减低组均值在胰腺队列由"
             f"{descriptions['krieger']}，在结直肠队列由{descriptions['gse294559']}。"
             f"胰腺队列仅{a['n_pairs']}株同时有可估表达差和实测药敏，Spearman ρ为{rho}（95%描述性区间{auc_interval}），现有数据不足以确定二者的关联方向（补图S16）。")
    resource=("PharmState Atlas本地预览按研究、供者、培养株、药物和签名来源组织数据。五个交互工具分别展示周期RNA差值、匹配基因集参照、三程序共低事件、"
              "通路的逐供者差异及同株体外药敏。用户可从修复相关表达差定位到可评供者、组内细胞数和实测药敏来源行，下载当前比较。"
              "通路页将历史基因集富集统计量与逐供者表达差分列。药敏页分别呈现Krieger的72小时增殖抑制、细胞死亡及LD50和乌得勒支的6天相对活力。")
    raw=SOURCE.read_bytes()
    target=DEST/"作者审阅稿_数据库工具与探索结果.docx"
    with ZipFile(SOURCE) as original:
        doc=ET.fromstring(original.read("word/document.xml"))
        body=doc.find(W+"body")
        old=[text_content(p) for p in body.findall(W+"p")]
        first=body.find(W+"p")
        title="作者审阅稿 · 数据库工具与探索结果增补 · 2026年11月30日"
        words=first.findall(".//"+W+"t")
        words[0].text=title
        for run in words[1:]:
            run.text=""
        paragraph_before(body,"同核开放、配对培养物与同区域组织",methods)
        paragraph_before(body,"已知整株周期表达后",results)
        paragraph_before(body,"作者声明",resource)
        after=[text_content(p) for p in body.findall(W+"p")]
        assert [p for p in after if p not in (methods,results,resource)]==[title]+old[1:]
        with ZipFile(target,"w") as out:
            for entry in original.infolist():
                data=ET.tostring(doc,encoding="UTF-8",xml_declaration=True,standalone=True) if entry.filename=="word/document.xml" else original.read(entry)
                out.writestr(entry,data)
    with ZipFile(SOURCE) as old_zip, ZipFile(target) as new_zip:
        assert old_zip.namelist()==new_zip.namelist()
        assert all(old_zip.read(p)==new_zip.read(p) for p in old_zip.namelist() if p!="word/document.xml")
    free=[controls[s,"fixed"]["complete"] for s in ("gse294559","krieger")]
    secondary=[controls[s,"symmetric"] for s in ("gse294559","krieger")]
    caption=("补图S16  伊立替康签名分组、DNA修复相关表达与同株实测药敏\n\n"
        "A、B　每行一位可评供者，每人一株肿瘤PDO。蓝色空心圆为仅校正RNA深度的签名高组减低组差，红色菱形为在完全相同的细胞或核上进一步校正周期后的差，横线连接同一供者的两种估计。单位为基因平均log1p(CP10k)。"
        "原150个成员中剔除7个签名或周期重叠基因。Krieger胰腺队列和GSE294559结直肠队列分别有140和142个主分析成员，跨队列共同成员为140个。"
        "胰腺7株、结直肠2株未达到共同支持门槛。所有登记供者及具体原因见逐点来源表。\n\n"
        "C　每位可评供者等权，线段表示20,000次供者重抽样所得的百分位数95%描述性区间。D　胰腺队列5株可评PDO的同株药敏。每点一株，AUC越高表示增殖抑制越强。"
        f"Spearman ρ为{rho}，{a['bootstrap_finite']}/{a['bootstrap_requested']}次重抽样相关系数有定义，95%区间为{auc_interval}。\n\n"
        f"匹配基因集参照　原固定读出要求随机评分基因与修复读出零重叠。结直肠和胰腺队列分别仅有{free[0]}和{free[1]}套匹配对照能覆盖各自全部真实可评供者，无法精确估计固定读出下的参照位置。"
        "另作敏感性比较，每套随机评分基因表与修复读出的重叠成员同时从真实和随机两端剔除，再在同一批可评培养株上比较两者的供者均值。"
        f"结直肠的{secondary[0]['ge']}/{secondary[0]['complete']}套和胰腺的{secondary[1]['ge']}/{secondary[1]['complete']}套达到或超过对应的真实均值。各套比较使用的读出成员随重叠情况而异。")
    (DEST/"补图S16_图注.txt").write_text(caption+"\n",encoding="utf-8-sig")
    (DEST/"增补段落与证据.md").write_text("# 数据库工具与探索结果增补\n\n"
        +"## 方法\n\n"+methods+" [冻结方案](../case/protocol.json)\n\n## 结果\n\n"+results+
        " [供者估计](../case/study_effects.csv) · [药敏估计](../case/auc_summary.csv)\n\n## 数据与代码可用性\n\n"+resource+
        " [网站快照来源](<../../../../PharmState Atlas/analysis-data/snapshot/manifest.json>)\n\n## 补图\n\n"+caption+
        "\n\n[图 S16](图S16_DNA修复与实测药敏.pdf) · [逐点来源表](图S16_逐点来源.csv) · [匹配参照](../controls/reference_summary.csv)\n",encoding="utf-8")
    audit={"source":str(SOURCE.relative_to(REPAIR)), "source_sha256":hashlib.sha256(raw).hexdigest(),
           "review_sha256":hashlib.sha256(target.read_bytes()).hexdigest(),
           "changes":["review version label","methods paragraph","exploratory results paragraph","local resource paragraph"],
           "source_paragraph_order_verified":True,"unchanged_other_parts":True,"existing_figures":5}
    (TASK/"audit/manuscript.json").write_text(json.dumps(audit,indent=2,ensure_ascii=False),encoding="utf-8")


if __name__=="__main__":
    main()

