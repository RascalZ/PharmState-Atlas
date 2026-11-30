"""Recolor the verified English vector supplements. All numerical inputs stay frozen.

Run this file with the project's scientific Python interpreter. Source vector
operations and embedded fonts are retained for S1-S7 and S9-S15. S8 and S16
retain their existing checked data pipeline and native plotting functions.
"""
from collections import Counter
from pathlib import Path
from io import BytesIO
import ast
import hashlib
import json
import math
import re
import sys

HERE = Path(__file__).resolve().parent
NEW = HERE.parents[1]
MAN = NEW.parent
OLD = MAN / "utrecht_figure_review_20261130"
SUP = NEW / "Supplementary figures"
SUP.mkdir(exist_ok=True)
sys.path.append(str(OLD / "work/lib"))
import pymupdf
from pypdf import PdfReader
from pypdf.generic import ContentStream, FloatObject, DecodedStreamObject

BLUE, TERRA, JADE = "4a7bb3", "c3634a", "369479"
WHEAT, GOLD, PLUM = "debc63", "92743e", "682c5f"
INK, MUTED, STONE, AXIS = "20191d", "554f4c", "736965", "93897f"
PALE, PAIR, WHITE = "f2ece6", "bcb2aa", "ffffff"

# The source names correspond to graphic roles in the frozen plotting scripts.
maps = {
    1: {"006954":JADE,"236498":BLUE,"ab4e17":TERRA,"73838c":STONE,
        "e7eef0":"efeae3","fff1e5":"faf3e3","eaf3ef":"eef5f1","56676a":AXIS},
    2: {"94c5bb":WHEAT,"9bc7c0":WHEAT,"86b7b0":WHEAT,"187768":GOLD,
        "b54c23":JADE,"fcf0de":"faf3e3"},
    3: {"006954":JADE,"73838c":STONE,"fff1e5":"faf3e3"},
    4: {"155781":BLUE,"a64719":TERRA,"344c62":STONE,"828b58":GOLD},
    5: {"007b82":PLUM,"a13c68":GOLD,"708591":PAIR},
    6: {"007983":PLUM,"993562":GOLD,"879aa3":PAIR},
    7: {"096d7a":PLUM,"b0523b":GOLD},
    9: {"155781":BLUE,"a64719":TERRA,"3e5666":STONE,"809298":PAIR},
    10: {"007c83":BLUE,"a13c68":BLUE,"8fa1ab":PAIR,"81939d":AXIS},
    11: {"007c83":TERRA,"a13c68":TERRA,"8fa1ab":PAIR,"81939d":AXIS},
    12: {"9c3867":PLUM,"156fa1":BLUE,"9b6226":GOLD,
         "286e91":BLUE,"188a79":WHEAT,"be6e30":TERRA},
    13: {"087983":MUTED,"9c3867":MUTED},
    14: {"087a82":BLUE,"9a3b69":TERRA},
    15: {"196488":WHEAT,"91471b":GOLD,"243944":JADE,"273943":MUTED},
}

def as_hex(operands):
    return "".join(f"{int(round(float(x)*255)):02x}" for x in operands)

def color_op(color, op):
    return ([FloatObject(int(color[i:i+2],16)/255) for i in (0,2,4)], op)

def mapped(color, n):
    if color in maps[n]:
        return maps[n][color]
    if color in {"2166ab","2166ac","2166aa","2166ad","2166b0","2166a8"}:
        return BLUE
    if color in {"ffffff","000000"}:
        return color
    red,green,blue = [int(color[i:i+2],16) for i in (0,2,4)]
    avg = .3*red+.59*green+.11*blue
    # Retain the original lightness hierarchy for axis strokes, secondary
    # legends, close-to-zero bands and paper neutrals.
    if avg < 62:
        return INK
    if avg < 122:
        return MUTED
    if avg < 145:
        return STONE
    if avg < 183:
        return AXIS
    if avg < 217:
        return PAIR
    if avg < 242:
        return PALE
    return "faf8f5"

def shape_points(ops):
    pts = []
    for args,op in ops:
        vals = [float(x) for x in args]
        if op in {b"m",b"l",b"c",b"v",b"y"}:
            pts.extend(zip(vals[::2],vals[1::2]))
        elif op==b"re":
            x,y,w,h=vals
            pts.extend([(x,y),(x+w,y+h)])
    return pts

def shape_ops(kind, center, radius):
    cx,cy=center
    k=0.55228474983*radius
    r=radius
    def cmd(op,*vals):
        return ([FloatObject(v) for v in vals],op)
    if kind=="circle":
        return [cmd(b"m",cx+r,cy),cmd(b"c",cx+r,cy+k,cx+k,cy+r,cx,cy+r),
                cmd(b"c",cx-k,cy+r,cx-r,cy+k,cx-r,cy),cmd(b"c",cx-r,cy-k,cx-k,cy-r,cx,cy-r),
                cmd(b"c",cx+k,cy-r,cx+r,cy-k,cx+r,cy),([],b"h")]
    if kind=="diamond":
        return [cmd(b"m",cx,cy+r),cmd(b"l",cx+r,cy),cmd(b"l",cx,cy-r),cmd(b"l",cx-r,cy),([],b"h")]
    return [cmd(b"re",cx-r,cy-r,2*r,2*r)]

def marker_style(n, fill, stroke, path, has_form_inheritance):
    pts=shape_points(path)
    if not pts:
        return
    x0,x1=min(x for x,y in pts),max(x for x,y in pts)
    y0,y1=min(y for x,y in pts),max(y for x,y in pts)
    width,height=x1-x0,y1-y0
    cx,cy=(x0+x1)/2,(y0+y1)/2
    color=fill if fill not in {None,"ffffff","000000"} else stroke
    curve=any(op==b"c" for _,op in path)
    # The chart and the legend use identical markers. When two former grey
    # groups have the same RGB, their original path identifies the method.
    if n in {1,3} and ("73838c" in (stroke,fill) or color in {"236498","ab4e17","006954"}) and .1<width<=14 and .1<height<=14:
        is_open="73838c" in (stroke,fill)
        if is_open:
            style=(BLUE,"circle") if curve else (TERRA,"square")
        elif color=="006954":
            style=(JADE,"diamond")
        elif color=="236498":
            style=(BLUE,"circle")
        else:
            style=(TERRA,"square")
        return (style[1],(cx,cy),max(width,height)/2,WHITE if is_open else style[0],style[0],.9)
    if n in {4,9} and .1<width<15 and .1<height<15:
        # In this source every 3-vertex marker is the Beyondcell method mark.
        triangle=sum(op==b"l" for _,op in path)==2 and not curve
        if triangle and (color=="a64719" or has_form_inheritance):
            # On S9, marker shape denotes the gene-set version. Retain a
            # filled circle for the 158-gene set in both lower panels.
            return ("square" if n==4 else "circle",(cx,cy),max(width,height)/2,TERRA,TERRA,.45)
    if n in {10,11} and color in {"007c83","a13c68"} and .1<width<=16 and .1<height<=16:
        method = BLUE if n==10 else TERRA
        return ("circle" if n==10 else "square",(cx,cy),max(width,height)/2,
                method if color=="007c83" else WHITE,method,1.05)
    if n==12 and fill=="172f3a" and 1<width<15 and 1<height<15:
        return ("diamond",(cx,cy),max(width,height)/2,JADE,JADE,.6)
    if n==13 and fill in {"087983","9c3867"} and width>.1 and height>.1:
        # Axes origins in the archived single-page Form are 66 and 439 pt.
        # A common neutral high/low key serves both panels in the top margin.
        method=MUTED if y0>250 else (BLUE if cx<420 else TERRA)
        return ("existing" if fill=="087983" else "outlined_bar",(cx,cy),0,method,method,1.15)

def edit_stream(raw,reader,n,is_leaf_form,counts):
    temp=DecodedStreamObject()
    temp.set_data(raw)
    cs=ContentStream(temp,reader)
    out=[]
    path_start=None
    fill=stroke=None
    stack=[]
    in_text=False
    paints={b"B",b"B*",b"b",b"b*",b"f",b"F",b"f*",b"S",b"s",b"n"}
    for args,op in cs.operations:
        before=len(out)
        if op==b"q":
            stack.append((fill,stroke))
        elif op==b"Q" and stack:
            fill,stroke=stack.pop()
        elif op==b"BT":
            in_text=True
        elif op==b"ET":
            in_text=False
        if op in {b"rg",b"RG"} and len(args)==3:
            color=as_hex(args)
            if op==b"rg":
                fill=color
            else:
                stroke=color
            result=mapped(color,n)
            if in_text and color=="ffffff" and n==13:
                result=INK
            out.append(color_op(result,op))
            counts["color_commands"]+=int(result!=color)
        elif op in {b"g",b"G"}:
            color=as_hex([args[0]]*3)
            if op==b"g":
                fill=color
            else:
                stroke=color
            out.append((args,op))
        elif op in paints and path_start is not None:
            path=out[path_start:]
            style=None if op==b"n" else marker_style(n,fill,stroke,path,is_leaf_form)
            if style:
                kind,center,radius,face,edge,weight=style
                if kind=="outlined_bar":
                    # The original bars use a zero-opacity stroke. Encode
                    # the visible outline as an even-odd fill so the source
                    # transparency state cannot suppress narrow low-score bars.
                    pts=shape_points(path)
                    x0,x1=min(x for x,y in pts),max(x for x,y in pts)
                    y0,y1=min(y for x,y in pts),max(y for x,y in pts)
                    inset=min(weight,(x1-x0)*.22,(y1-y0)*.22)
                    def rect(a,b,w,h):
                        return ([FloatObject(v) for v in (a,b,w,h)],b"re")
                    new_path=[rect(x0,y0,x1-x0,y1-y0),rect(x0+inset,y0+inset,x1-x0-2*inset,y1-y0-2*inset)]
                    out[path_start:]=[([],b"q"),color_op(face,b"rg"),*new_path,([],b"f*"),([],b"Q")]
                else:
                    new_path = path if kind=="existing" else shape_ops(kind,center,radius)
                    out[path_start:]=[([],b"q"),color_op(face,b"rg"),color_op(edge,b"RG"),
                                       ([FloatObject(weight)],b"w"),*new_path,([],b"B"),([],b"Q")]
                counts["restyled_marks"]+=1
            else:
                out.append((args,op))
            path_start=None
        elif n==13 and in_text and fill=="ffffff" and op in {b"TJ",b"Tj"}:
            out.extend([([],b"q"),color_op(INK,b"rg"),(args,op),([],b"Q")])
        elif n==15 and in_text and fill=="243944" and op in {b"TJ",b"Tj"}:
            out.extend([([],b"q"),color_op(MUTED,b"rg"),(args,op),([],b"Q")])
        else:
            out.append((args,op))
        if op in {b"m",b"re"} and path_start is None:
            path_start=before
    cs.operations=out
    return cs.get_data()

def recolor(n,source,dest):
    with pymupdf.open(source) as doc:
        reader=PdfReader(source)
        counts=Counter()
        forms=doc[0].get_xobjects()
        ids=set(doc[0].get_contents())|{x[0] for x in forms}
        for xref in sorted(ids):
            raw=doc.xref_stream(xref)
            if not raw:
                continue
            is_leaf_form=(xref in {x[0] for x in forms} and len(raw)<1450 and b"BT" not in raw and b" Do" not in raw)
            doc.update_stream(xref,edit_stream(raw,reader,n,is_leaf_form,counts))
        doc.save(dest,garbage=4,deflate=True)
    return counts

def render_native(n):
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    old_script=OLD / "work/main_figures.py"
    source=old_script.read_text(encoding="utf-8")
    nodes={n.name:n for n in ast.parse(source).body if isinstance(n,ast.FunctionDef)}
    selected=["header","panel","rowaxis","finish",f"s{n}"]
    code="\n".join(ast.get_source_segment(source,nodes[k]) for k in selected)
    code=code.replace("#85939b","#93897F").replace("#A8B6BF","#BDB4AC")
    if n==8:
        code=code.replace("('Observed',grey,'o'),('Linear model (M2)',blue,'^'),('Standardized logistic model',red,'s')",
                          "('Observed','#369479','D'),('Linear model (M2)','#736965','^'),('Standardized logistic model','#682C5F','s')")
        code=code.replace("weight='bold',size=10)","weight='bold',size=10,color=blue if j==0 else red)")
        code=code.replace("size=6.4,color=red","size=6.4,color='#554F4C'")
    else:
        code=code.replace("edgecolor=blue,s=23","edgecolor='#736965',s=23").replace("k,c=red,s=19","k,c='#369479',s=19")
        code=code.replace("mec=blue,label='RNA depth","mec='#736965',label='RNA depth")
        code=code.replace("color=red,label='RNA depth","color='#369479',label='RNA depth")
        code=code.replace("'depth',blue,'o'","'depth','#736965','o'").replace("'depth_cycle',red,'D'","'depth_cycle','#369479','D'")
        code=code.replace("inhibition_auc,c=blue,s=19","inhibition_auc,c='#369479',s=19,marker='D'")
    plt.rcParams.update({"font.family":"Arial","axes.grid":False,"pdf.fonttype":42,"svg.fonttype":"none",
                        "axes.spines.right":False,"axes.spines.top":False,"axes.labelcolor":"#20191D","text.color":"#20191D",
                        "font.size":8,"axes.titlesize":9,"axes.labelsize":8,"xtick.labelsize":7,"ytick.labelsize":7,
                        "xtick.major.size":2.4,"ytick.major.size":2.4,"axes.edgecolor":"#93897F",
                        "xtick.color":"#554F4C","ytick.color":"#554F4C"})
    scope={"np":np,"pd":pd,"plt":plt,"Line2D":Line2D,"SUP":SUP,
           "EXP":MAN.parent/"exploration","BASE":MAN/"round2_spacing_20261127",
           "DB":MAN/"utrecht_results_20261130"/"数据库图与补充材料",
           "blue":"#"+BLUE,"red":"#"+TERRA,"ink":"#"+INK,"grey":"#"+MUTED}
    exec(code,scope)
    scope[f"s{n}"]()

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    records=[]
    for n in range(1,17):
        stem=f"Figure_S{n}"
        source=OLD/"Supplementary figures"/(stem+".pdf")
        dest=SUP/(stem+".pdf")
        if n in {8,16}:
            render_native(n)
            counts={"native_rerender":True}
        else:
            counts=dict(recolor(n,source,dest))
        with pymupdf.open(source) as original, pymupdf.open(dest) as updated:
            a,b=original[0],updated[0]
            assert a.rect==b.rect
            txt=b.get_text()
            # Compare each character after whitespace removal. Font subset
            # ordering may rearrange spans, especially in native MPL exports.
            clean=lambda s:Counter(re.sub(r"\s","",s))
            assert clean(a.get_text())==clean(txt),(stem,clean(a.get_text())-clean(txt),clean(txt)-clean(a.get_text()))
            assert not re.search(r"[\u3400-\u9fff]",txt),stem
            pa,pb=a.get_pixmap(),b.get_pixmap()
            changed=sum(x!=y for x,y in zip(pa.samples,pb.samples))
            assert changed>2000,(stem,changed)
            old_drawings,new_drawings=a.get_drawings(),b.get_drawings()
            if n not in {8,16}:
                assert len(old_drawings)==len(new_drawings),(stem,len(old_drawings),len(new_drawings))
                for v,w in zip(old_drawings,new_drawings):
                    # Preserve the original center for every data mark, legend
                    # key, bar, reference line and interval, including curves.
                    center=lambda q: ((q["rect"].x0+q["rect"].x1)/2,(q["rect"].y0+q["rect"].y1)/2)
                    x,y=center(v);u,z=center(w)
                    assert abs(x-u)<.04 and abs(y-z)<.04,(stem,v["seqno"],(x,y),(u,z))
            b.get_pixmap(dpi=300,alpha=False).save(SUP/(stem+".png"))
        records.append({"figure":stem,"source":str(source.relative_to(MAN)),"source_sha256":digest(source),
                        "output_sha256":digest(dest),"vector_elements_before":len(old_drawings),
                        "vector_elements_after":len(new_drawings),"changed_rgb_channels_72dpi":changed,**counts})
        print(stem,counts,flush=True)
    (HERE/"verification.json").write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding="utf-8")

if __name__=="__main__":
    main()

