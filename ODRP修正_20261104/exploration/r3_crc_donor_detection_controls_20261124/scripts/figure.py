"""Draw the common-depth denominators and a one-page, outcome-blind review copy."""
import os
from pathlib import Path
from common import *
os.environ["MPLCONFIGDIR"]=str(ROOT/"cache/matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import numpy as np
from PIL import Image

fig_dir=ROOT/"figures"
fig_dir.mkdir(exist_ok=True)
font_file=Path("C:/Windows/Fonts/msyh.ttc")
font_manager.fontManager.addfont(str(font_file))
family=font_manager.FontProperties(fname=str(font_file)).get_name()
plt.rcParams.update({"font.family":family,"axes.unicode_minus":False,"pdf.fonttype":42,"font.size":9,
                     "axes.spines.top":False,"axes.spines.right":False,"axes.spines.left":False})
ink="#20303A"; faint="#DCE2E6"; blue="#195F86"; brown="#92451A"
def panel_plot():
    d=read(ROOT/"tables/donor_summary.csv"); banks=read(ROOT/"tables/bank_summary.csv").set_index("bank")
    figure, axes=plt.subplots(1,2,figsize=(8.25,5.35),sharey=True)
    figure.subplots_adjust(left=.175,right=.975,top=.805,bottom=.215,wspace=.10)
    figure.text(.04,.95,"共同 RNA 深度范围内的高、低组核数",fontsize=16,weight="bold",color=ink)
    figure.text(.04,.895,"GSE294559 结直肠肿瘤 PDO  ·  同一批 9 位供者，各 1 份培养物",fontsize=10,color=ink)
    points=[]
    for ax,bank in zip(axes,("A","B")):
        sub=d[d.bank==bank].sort_values("donor_id")
        ax.set_title(f"{bank} 库   {int(banks.loc[bank,'n_technical_full9'])}/199 套覆盖全部 9 人",loc="left",fontsize=10.2,pad=9,color=ink)
        ax.set_xlim(0,1400);ax.set_ylim(8.5,-.65)
        ax.axvline(100,color="#606970",lw=.9,linestyle=(0,(2.6,2)),zorder=1)
        ax.set_xticks([0,400,800,1200]);ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:,.0f}"))
        ax.grid(axis="x",color=faint,lw=.55)
        ax.tick_params(axis="y",length=0,labelsize=9,pad=6)
        ax.tick_params(axis="x",length=2,color="#677780",labelcolor=ink)
        ax.spines["bottom"].set_color("#89969C")
        ax.set_yticks(np.arange(len(sub)),[f"{x.donor_id.split('::')[-1]}  ({x.n_registered:,})" for x in sub.itertuples()])
        for pos,x in enumerate(sub.itertuples()):
            for key,cn,dy,color,marker in [("high","同高",-.15,blue,"o"),("low","同低",.15,brown,"s")]:
                low,mid,high=[getattr(x,f"supported_{key}_{suffix}") for suffix in ("min","median","max")]
                ax.plot([low,high],[pos+dy,pos+dy],color=color,lw=1.8,solid_capstyle="round",zorder=2)
                ax.scatter(mid,pos+dy,s=24,marker=marker,color=color,edgecolor="white",linewidth=.4,zorder=3)
                points.append(dict(version=VERSION,bank=bank,donor_id=x.donor_id,unit_id=x.unit_id,GEX_gsm=x.GEX_gsm,
                    tail=key,registered_nuclei=x.n_registered,qualified_technical_lists=x.n_technical,
                    min_n=low,median_n=mid,max_n=high,source="tables/donor_summary.csv"))
    handles=[Line2D([0],[0],color=blue,marker="o",lw=1.6,label="两法同高"),
             Line2D([0],[0],color=brown,marker="s",lw=1.6,label="两法同低"),
             Line2D([0],[0],color="#606970",ls="--",lw=1,label="每尾门槛 100 核")]
    figure.text(.56,.13,"每套对照在共同深度内保留的核数",ha="center",color=ink,fontsize=10)
    figure.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.044),ncol=3,frameon=False,fontsize=9.2)
    figure.text(.5,.026,"点为 199 套的中位数，横线为最小至最大值。供者名后为登记核数，同一批核在各名单中重复使用。",ha="center",color=ink,fontsize=8.5)
    figure.savefig(fig_dir/"CRC_DD_support.pdf")
    figure.savefig(fig_dir/"CRC_DD_support.png",dpi=300,facecolor="white")
    write(fig_dir/"support_points.csv",points);plt.close(figure)
    im=Image.open(fig_dir/"CRC_DD_support.png")
    return dict(pixels=list(im.size),dpi=list(im.info["dpi"]),figure_inches=[8.25,5.35],
                point_rows=len(points),source=record(fig_dir/"support_points.csv"))
def one_page():
    # The PDF and Markdown report use the same independently verified CSV values.
    b=read(ROOT/"tables/bank_summary.csv").set_index("bank")
    c=read(ROOT/"tables/donor_controls.csv")
    d=read(ROOT/"tables/donor_summary.csv")
    assert list(b.n_technical_full9)==[199,199] and c.depth_design_pass.all()
    assert b.rank_k.isna().all() and b.rank_m.isna().all()
    f=plt.figure(figsize=(8.27,11.69))
    def txt(y,msg,size=10.8,weight="normal",color=ink):
        f.text(.088,y,msg,fontsize=size,weight=weight,color=color,va="top",linespacing=1.52)
    def rule(y):
        f.add_artist(Line2D([.088,.913],[y,y],transform=f.transFigure,color=faint,lw=1))
    txt(.934,"R3 补充检验    /    GSE294559",11,color=blue)
    txt(.896,"逐供者检出率匹配后，九人均有分组支持",18.5,"bold")
    txt(.845,"同一批 9 位结直肠肿瘤 PDO 供者，各 1 份培养物，共 48,827 个登记核。")
    txt(.803,"能否分组并比较相近测序深度的核？",13,"bold")
    ax=f.add_axes([.088,.658,.824,.116]);ax.axis("off")
    rows=[]
    for bank in ("A","B"):
        z=b.loc[bank]
        rows.append([bank,f"{int(z.n_match_pass)}/199",f"{int(z.n_technical_full9)}/199","1,791/1,791",f"{int(z.min_supported_high)} / {int(z.min_supported_low)}"])
    table=ax.table(cellText=rows,colLabels=["对照库","匹配通过","覆盖全 9 人","名单 × 供者通过","各尾最小核数¹"],
                   cellLoc="center",colLoc="center",bbox=[0,0,1,1],colWidths=[.12,.19,.23,.27,.19])
    table.auto_set_font_size(False);table.set_fontsize(10)
    for (i,j),cell in table.get_celld().items():
        cell.set_linewidth(.55);cell.set_edgecolor(faint);cell.set_facecolor("#EAF0F2" if i==0 else "white")
        cell.get_text().set_color(ink)
    txt(.638,"¹ 共同 RNA 深度内的同高 / 同低核数，两端的最小值分别计算。门槛为每尾 100 核。",9)
    txt(.597,"原先抽查的 6 套和另外 392 套均已逐人核对。两个库各自的 199 套覆盖\n全部供者，所有 3,582 个设计均通过混合深度分箱、矩阵秩及组别可区分性检查。")
    rule(.53)
    txt(.511,"有多少套达到真实周期 RNA 差？",13,"bold")
    txt(.472,"新排名待科学放行。原规则下，真实签名的九人等权周期差为 +0.087826。\n现有 release 允许分组和深度诊断。新对照的效应、对照分布和达到套数均待估。\n每库 199 是当前技术候选上限，最终分母取决于含周期读数的 M1 资格。")
    txt(.355,"逐人复核",13,"bold")
    txt(.318,"P005 的归档真实差为 −0.005269（893 / 744 核）。P007 为 +0.072237\n（896 / 816 核）。P007 下调臂检出率的中位差由原库 −3.27 个百分点缩到\nA 库 −0.73、B 库 −0.71 个百分点。两位供者在两库各通过 199/199 套。")
    rule(.218)
    txt(.198,"稿件处理",13,"bold")
    txt(.160,"图 1B 保留原规则的结直肠 0/170、Krieger 胰腺 0/191。图注可明确原参照匹配\n平均表达和平均检出率。新补图展示逐人分组及深度覆盖。局部科学放行后，\n按冻结规则比较同单位、全九人的周期差，并分别给出 A、B 的排名。")
    txt(.055,"CRC-DD-R3-v1.0     ·     2026-11-24     ·     逐核来源、逐人表及独立回查见同目录",8.2,color="#50606B")
    f.savefig(ROOT/"一页结论.pdf");plt.close(f)
if __name__=="__main__":
    metrics=panel_plot()
    one_page()
    save(ROOT/"checks/figure.json",dict(time_beijing=now(),version=VERSION,**metrics,
        software=matplotlib.__version__,font=font_file.name,outputs=[record(fig_dir/"CRC_DD_support.pdf"),
        record(fig_dir/"CRC_DD_support.png"),record(ROOT/"一页结论.pdf")]))
