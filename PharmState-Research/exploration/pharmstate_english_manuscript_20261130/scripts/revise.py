"""Add the Atlas and the bounded DNA repair comparison to the preserved Utrecht master."""
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

from lxml import etree as E
from PIL import Image

TASK=Path(__file__).resolve().parents[1]
BASE=TASK/"audit/utrecht_before.docx"
STAGED=TASK/"audit/utrecht_revised.docx"
IMAGE=TASK/"figures/Fig6_PharmState_Atlas.png"
NS={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main",
    "r":"http://schemas.openxmlformats.org/officeDocument/2006/relationships",
    "pr":"http://schemas.openxmlformats.org/package/2006/relationships",
    "wp":"http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing",
    "a":"http://schemas.openxmlformats.org/drawingml/2006/main",
    "pic":"http://schemas.openxmlformats.org/drawingml/2006/picture"}
W="{"+NS["w"]+"}"
R="{"+NS["r"]+"}"
BASE_HASH="63edcc645ea92acc4993d59a750a0da8f36e2be3ed96b757740b514533ff5a6b"
COMMIT="30d986a3353bc8c9d7c57d25d820ef683f1656a9"

SIGNATURE=("药物签名取自Beyondcell药物敏感性签名集（SSc）。六种药物的11条签名及其各自250个上调与250个下调成员，取自Beyondcell 2.2.2的归档文件SSc.RData。原药物标识和药筛来源取自同一提交的drugInfo.RData。"
           "CTRP、GDSC和PRISM为签名的来源研究。sig-20898为SSc中伊立替康的签名标识，对应GDSC原药物号1088和PubChem CID 60838。本文以SSc归档提交界定版本；培养株的实测药敏另按试验药物、研究与培养株核对。〔15，20〕")
PATHWAY=("人类通路成员使用Molecular Signatures Database（MSigDB）Hallmark集合2025.1.Hs版，以基因符号文件h.all.v2025.1.Hs.symbols.gmt为准。〔16，21〕"
         "在Krieger胰腺癌与GSE294559结直肠癌肿瘤PDO中，我们另以伊立替康签名检验DNA修复相关表达。HALLMARK_DNA_REPAIR（M5898）含150个成员；剔除1个签名成员和6个周期成员后，每个研究只使用该研究所有培养株均可测的成员，分别为140个和142个。跨两研究共同的140个成员及保留重叠基因的原集各作敏感性分析。"
         "每个细胞或细胞核的读数取这些基因的平均log1p(CP10k)。在UCell与Beyondcell共同判为高或共同判为低的观测中，先限定深度与周期都有共同支持的范围，在同一批观测上分别拟合仅含深度与同时含深度和周期的模型，再按供者等权汇总。"
         "本项小样本探索另按冻结方案，在至少2位供者可评时按供者重抽样20,000次，报告均值的描述性95%区间。对同株伊立替康72小时增殖抑制AUC与表达差估计Spearman秩相关，按供者成对重抽样。")
ASSAY=("网站保留两个试验的原始终点。Krieger等的胰腺导管腺癌PDO单细胞研究登记于EGA（EGAS00001004661），处理后数据见Zenodo记录5552404。药敏取自论文补充表6。12株与6种单药组成72个株–药配对，记录72小时增殖抑制AUC（原列AUCpi）、细胞死亡AUC（原列AUC）及半数致死浓度（LD50，nM）。两个AUC增大分别表示抑制或细胞死亡增强。39条LD50仅报告浓度下界，按右删失保存。〔2〕"
       "van de Wetering等的基础培养整株表达芯片来自GEO系列GSE64392；论文补充表S2b中伊立替康母药单药的60条实测记录来自18位供者的19株肿瘤PDO。其6天相对活力AUC增大表示剩余活力较高，按株取重复中位数，保留作者表的原行号。〔1〕")
RESULT=("校正深度与周期所需的共同支持在结直肠队列9位供者中有7位、胰腺队列12位供者中有5位满足。仅校正深度时，签名共同高组减低组的平均DNA修复表达差在结直肠和胰腺队列分别为+0.0078和+0.0096。"
        "在相同细胞或核上加入周期校正后，结直肠队列降至+0.0061（描述性95%供者重抽样区间+0.0013至+0.0103），7位中6位仍为正；胰腺队列降至+0.0033（−0.0037至+0.0104），5位中3位仍为正。"
        "胰腺队列的12株均有伊立替康实测药敏，其中5株同时有可估的表达差。表达差与同株72小时增殖抑制AUC的Spearman ρ为−0.50（描述性95%区间−1.00至+1.00），现有数据不足以确定关联方向（补图S16）。")
CONTROL=("固定修复基因集合并要求随机评分基因与其完全无重叠时，两队列各只有1套合格参照覆盖该队列全部可评供者。另将每套随机评分基因与修复集合的重叠成员从对应的真实和随机两种比较中同时剔除，结直肠队列0/170套、胰腺队列22/191套随机参照达到或超过对应的真实均值。"
         "各参照保留的读出基因随重叠而异，这项敏感性分析只能描述该比较规则下的相对位置（补图S16）。")
RESOURCE=("PharmState Atlas按研究、供者、培养株、药物和签名来源组织患者来源肿瘤模型的药物签名与体外反应证据。目录含11项研究，7项有逐行检索证据。747条可检索记录包括483条比较或对照、132条培养株签名评分和132条实测记录（Krieger 72条、乌得勒支60条）。这些数量按记录计，同一供者可贡献多条（图6A、C）。"
          "五项工具分别提供周期RNA差、匹配基因集比较、三程序共低比例、通路与供者比较、同株实测药敏配对。用户可追踪单个数据点的供者、培养株、原文件与行号，并导出所选记录。")
HIST=("通路工具将历史富集与本次供者分析分别呈现。历史部分覆盖Krieger队列中164个比较与排名背景组合、50个Hallmark基因集，共8,199条已计算结果。页面给出标准化富集分数（NES）、排名背景，以及单次比较内和同一分析族与排名背景内的Benjamini–Hochberg校正值。"
      "供者部分报告同株高、低组的表达均值差、支持细胞数和估计资格。以结直肠队列为例，可从7/9位可评供者的汇总查看每株的校正前后差值（图6B）。同株配对工具按来源和终点展示实测值，保留单位、时间、方向和删失状态；胰腺队列的5个伊立替康配对点均可追溯到对应培养株及药敏来源行（图6D）。")
AVAIL=("PharmState Atlas英文界面以本机只读预览提供。研究目录与基础证据表使用2026年11月24日快照r1-table1-20261124-s6；通路与药敏工具使用2026年11月30日快照pharmstate-tools-20261130。"
       "版本清单记录输入表、行数和SHA-256指纹。检索页和分析工具提供筛选结果及其来源，补图S16逐点表保留全部登记供者和未能估计的原因。")
CAPTION=("A  英文检索页的实际浏览器截图，示例限定Krieger研究和伊立替康。B  通路工具的实际截图，展示结直肠肿瘤PDO中经深度和周期校正的DNA修复表达差及供者分母。"
         "C  从检索接口按记录类型汇总。比较与对照含匹配基因表等图源记录；横轴按记录计。D  5株可评胰腺PDO的同株配对，每点一株，标签为研究内培养株编号。"
         "横轴为校正后的共同高组减低组DNA修复表达差（平均log1p(CP10k)），纵轴为72小时伊立替康增殖抑制AUC，数值越大表示抑制越强。12株均有实测值，其中7株因分组共同支持不足未进入散点图。")


def contents(p):
    return "".join(p.xpath(".//w:t/text()",namespaces=NS))


def copied_paragraph(template, text):
    p=E.Element(W+"p")
    props=template.find(W+"pPr")
    if props is not None:
        p.append(deepcopy(props))
    r=E.SubElement(p,W+"r")
    E.SubElement(r,W+"t").text=text
    return p


def append_text(p,text):
    r=E.SubElement(p,W+"r"); E.SubElement(r,W+"t").text=text


def main():
    assert sha256(BASE.read_bytes()).hexdigest()==BASE_HASH
    with ZipFile(BASE) as z:
        doc=E.fromstring(z.read("word/document.xml"))
        rels=E.fromstring(z.read("word/_rels/document.xml.rels"))
        body=doc.find(W+"body"); orig=body.findall(W+"p")
        baseline=[contents(p) for p in orig]
        assert len(orig)==104 and baseline[52] and baseline[88].startswith("19. ")
        title_runs=orig[0].findall(".//w:t",NS)
        assert baseline[0].endswith("2026年11月24日")
        title_runs[0].text=baseline[0].replace("2026年11月24日","2026年11月30日")
        for run in title_runs[1:]: run.text=""
        append_text(orig[4]," 在配套数据库PharmState Atlas中，按研究和培养株连接签名、细胞状态与实测终点。")
        def put_before(anchor,template,text):
            new=copied_paragraph(orig[template],text)
            orig[anchor].addprevious(new)
            return new
        put_before(18,17,SIGNATURE)
        put_before(23,20,"伊立替康签名与DNA修复相关表达")
        put_before(23,21,PATHWAY)
        put_before(32,21,ASSAY)
        put_before(43,37,"校正细胞周期后，DNA修复相关表达差缩小")
        put_before(43,38,RESULT)
        put_before(43,38,CONTROL)
        idx=baseline.index("讨论")
        put_before(idx,37,"数据库连接培养株内的表达状态与同株实测药敏")
        put_before(idx,38,RESOURCE)
        put_before(idx,38,HIST)
        put_before(67,66,AVAIL)
        append_text(orig[68]," 数据库总览图中的网页面板截自本机运行的英文网站，统计图依据同版网页接口和归档的逐株数据绘制。")
        # Add explicit archive locators without modifying existing numbered references or hyperlinks.
        def add_rel(kind,url,external=False):
            rid="rId"+str(1+max(int(x.get("Id")[3:]) for x in rels if x.get("Id","").startswith("rId") and x.get("Id")[3:].isdigit()))
            attrs={"Id":rid,"Type":NS["r"]+"/"+kind,"Target":url}
            if external: attrs["TargetMode"]="External"
            E.SubElement(rels,"{"+NS["pr"]+"}Relationship",**attrs)
            return rid
        def link(p,url,label):
            h=E.SubElement(p,W+"hyperlink"); h.set(R+"id",add_rel("hyperlink",url,True))
            r=E.SubElement(h,W+"r"); pr=E.SubElement(r,W+"rPr")
            E.SubElement(pr,W+"color").set(W+"val","136753"); E.SubElement(pr,W+"u").set(W+"val","single")
            E.SubElement(r,W+"t").text=label
        refs=[("20. CNIO Bioinformatics Unit. Beyondcell 2.2.2. Sensitivity Signature Collection and drug metadata. Commit "+COMMIT+". ",
               [("https://github.com/cnio-bu/beyondcell/blob/"+COMMIT+"/data/SSc.RData","SSc.RData"),("https://github.com/cnio-bu/beyondcell/blob/"+COMMIT+"/data/drugInfo.RData","drugInfo.RData")]),
              ("21. Molecular Signatures Database. Human Hallmark gene sets, release 2025.1.Hs. ",
               [("https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/h.all.v2025.1.Hs.symbols.gmt","Archived GMT"),("https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/HALLMARK_DNA_REPAIR.html","HALLMARK_DNA_REPAIR (M5898)")])]
        for prefix,links in refs:
            p=put_before(89,88,prefix)
            for k,(url,label) in enumerate(links):
                if k: append_text(p," · ")
                link(p,url,label)
        # Use the base manuscript's main-figure template and keep its original five image parts intact.
        section=body.find(W+"sectPr")
        section.addprevious(copied_paragraph(orig[101],"图6 PharmState Atlas数据库总览与同株药敏实例"))
        pic=deepcopy(orig[102])
        embed=add_rel("image","media/fig6_pharmstate_atlas.png")
        bitmap=pic.find(".//a:blip",NS)
        bitmap.set(R+"embed",embed)
        # The template also embeds Figure 5 as an SVG fallback; this figure uses its own publication-resolution raster.
        for extension in list(bitmap):
            bitmap.remove(extension)
        image_id=1+max(int(a.get("id")) for a in doc.findall(".//wp:docPr",NS))
        for name in (".//wp:docPr",".//pic:cNvPr"):
            node=pic.find(name,NS); node.set("id",str(image_id)); node.set("name","Figure 6. PharmState Atlas")
            node.set("descr","English-language Atlas search and pathway views, evidence record counts, and five matched irinotecan assays.")
        w,h=Image.open(IMAGE).size
        cx=5847000
        for name in (".//wp:extent",".//a:xfrm/a:ext"):
            node=pic.find(name,NS);node.set("cx",str(cx));node.set("cy",str(round(cx*h/w)))
        section.addprevious(pic);section.addprevious(copied_paragraph(orig[103],CAPTION))
        # All original nodes are preserved in their original order, with one declared addendum.
        after=[contents(p) for p in orig]
        assert [v for i,v in enumerate(after) if i not in (0,4,68)]==[v for i,v in enumerate(baseline) if i not in (0,4,68)]
        assert all(after[i].startswith(baseline[i]) for i in (4,68))
        with ZipFile(STAGED,"w",compression=ZIP_DEFLATED) as output:
            for entry in z.infolist():
                if entry.filename=="word/document.xml": data=E.tostring(doc,encoding="UTF-8",xml_declaration=True,standalone=True)
                elif entry.filename=="word/_rels/document.xml.rels": data=E.tostring(rels,encoding="UTF-8",xml_declaration=True,standalone=True)
                else: data=z.read(entry)
                output.writestr(entry,data)
            output.writestr("word/media/fig6_pharmstate_atlas.png",IMAGE.read_bytes())
    with ZipFile(STAGED) as zz,ZipFile(BASE) as src:
        assert zz.testzip() is None
        assert all(src.read(n)==zz.read(n) for n in src.namelist() if n not in {"word/document.xml","word/_rels/document.xml.rels"})
        assert len(doc.findall(".//wp:inline",NS))==6
    (TASK/"audit/document.json").write_text(json.dumps({"baseline_sha256":BASE_HASH,
        "updated_sha256":sha256(STAGED.read_bytes()).hexdigest(),"original_body_paragraphs":len(baseline),
        "original_media_preserved":True,"original_utrecht_paragraphs_preserved":True,"figures":6,
        "image_sha256":sha256(IMAGE.read_bytes()).hexdigest(),"figure_legend":CAPTION},ensure_ascii=False,indent=2),encoding="utf-8")
    print(STAGED)


if __name__=="__main__":
    main()
