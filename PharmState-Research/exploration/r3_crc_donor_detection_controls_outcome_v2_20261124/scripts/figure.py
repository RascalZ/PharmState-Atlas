"""Exploratory manuscript supplement: empirical distributions, individual donors, and leave-one results."""
from context import *
os.environ["MPLCONFIGDIR"]=str(ROOT/"cache/matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from PIL import Image

FIG=ROOT/"figures"
FIG.mkdir(parents=True,exist_ok=True)
font=Path("C:/Windows/Fonts/msyh.ttc")
font_manager.fontManager.addfont(str(font))
family=font_manager.FontProperties(fname=str(font)).get_name()
plt.rcParams.update({"font.family":family,"pdf.fonttype":42,"axes.unicode_minus":False,"font.size":9,
                     "axes.edgecolor":"#A0A9AE","xtick.color":"#273943","ytick.color":"#273943"})
ink="#243944"; blue="#196488"; orange="#91471B"; grid="#DBE0E3"
colors={"A":blue,"B":orange}; markers={"A":"o","B":"s"}
def fmt(x,n=4):
    return f"{x:+.{n}f}".replace("-","−")
def setup(ax):
    ax.spines[["top","right","left"]].set_visible(False)
    ax.tick_params(axis="y",length=0,pad=5)
    ax.tick_params(axis="x",length=2.5)
    ax.set_axisbelow(True);ax.grid(axis="x",color=grid,linewidth=.6)
def main():
    bank=read(TAB/"bank_summary.csv").set_index("bank"); sets=read(TAB/"control_summary.csv")
    donors=read(TAB/"donor_summary.csv")
    loo=read(TAB/"leave_one_donor.csv").query("denominator_rule=='fixed_full_nine'")
    ref=bank.loc["A","real_mean"]; assert abs(ref-bank.loc["B","real_mean"])<1e-14
    fig=plt.figure(figsize=(8.4,7.85))
    gs=fig.add_gridspec(2,2,height_ratios=[.81,1.23],width_ratios=[1.20,1],left=.105,right=.967,top=.851,bottom=.212,hspace=.39,wspace=.40)
    a=fig.add_subplot(gs[0,:]);b=fig.add_subplot(gs[1,0]);c=fig.add_subplot(gs[1,1])
    fig.text(.050,.961,"逐供者检出率匹配后的伊立替康签名与周期 RNA",weight="bold",fontsize=17,color=ink)
    fig.text(.050,.916,"GSE294559   ·   9 位结直肠肿瘤 PDO 供者，各 1 份培养物   ·   A、B 两库各 199 套对照",fontsize=10.5,color=ink)
    setup(a);a.set_title("A   九位供者等权的周期 RNA 差",loc="left",fontsize=12.5,color=ink,pad=8,weight="bold")
    src=[]
    xmin=min(-.015,sets.loc[sets.full_nine,"control_mean"].min()-.004); xmax=max(.10,ref+.012)
    for k,ls in [("A","-"),("B","--")]:
        z=sets[(sets.bank==k)&sets.full_nine].sort_values(["control_mean","set_id"])
        m=len(z); yy=np.arange(1,m+1)/m
        a.step(np.r_[xmin,z.control_mean,xmax],np.r_[0.,yy,1.],where="post",lw=1.8,ls=ls,color=colors[k],label=f"{k} 库")
        for rank,row in enumerate(z.itertuples(index=False),1):
            src.append(dict(panel="A",bank=k,set_id=row.set_id,control_mean=row.control_mean,real_mean=row.real_same_mean,
                        cumulative=rank/m,rank_m=m,version=VERSION))
    a.axvline(ref,color=ink,lw=1.3,ls=":")
    a.text(ref-.001,1.07,"真实签名 "+fmt(ref),color=ink,ha="right",va="center",fontsize=9.7)
    a.text(.064,.49,"达到真实均值的套数\n"+"\n".join(f"{k} 库   {int(bank.loc[k,'rank_k'])}/{int(bank.loc[k,'rank_m'])}" for k in ("A","B")),color=ink,fontsize=9.5,linespacing=1.42)
    a.legend(loc="upper left",frameon=False,ncol=2,fontsize=9.2,handlelength=2.4,columnspacing=1.2)
    a.set(xlim=(xmin,xmax),ylim=(-.025,1.115),yticks=[0,.5,1],ylabel="累计名单比例")
    a.yaxis.set_major_formatter(FuncFormatter(lambda v,pos:f"{v:.0%}"))
    a.set_xlabel("高组减低组，平均 log1p(CP10k)")
    a.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:"0" if abs(v)<1e-12 else f"{v:.2f}"))
    groupb=[];groupc=[]
    for ax,title in [(b,"B   每位供者的周期 RNA 差"),(c,"C   逐位留出后的八人均值")]:
        setup(ax);ax.set_title(title,loc="left",color=ink,weight="bold",fontsize=12,pad=11)
        ax.set_ylim(8.53,-.58);ax.set_yticks(range(9),[f"P{i:03}" for i in range(1,10)])
        ax.set_xlabel("周期 RNA 差，平均 log1p(CP10k)",fontsize=8.5)
    b.axvline(0,color="#687986",ls=":",lw=.8);b.set_xlim(-.025,.198);b.set_xticks([0,.05,.10,.15])
    c.set_xlim(.040,.104);c.set_xticks([.04,.06,.08,.10])
    for i,unit in enumerate(UNITS):
        d=STUDY+"::"+unit.split("_")[-1]
        rr=donors[donors.donor_id==d].set_index("bank")
        ll=loo[loo.omitted_donor==d].set_index("bank")
        for k,off in (("A",-.17),("B",.17)):
            p=rr.loc[k]; l=ll.loc[k]
            b.plot([p.control_p025,p.control_p975],[i+off]*2,color=colors[k],lw=1.7,solid_capstyle="round")
            b.scatter([p.control_median],[i+off],marker=markers[k],s=23,color=colors[k],linewidth=.4,edgecolor="white",zorder=3)
            c.scatter(l.control_max,i+off,marker=markers[k],s=23,color=colors[k],linewidth=.35,edgecolor="white",zorder=3)
            groupb.append(dict(panel="B",version=VERSION,bank=k,donor_id=d,GEX_gsm=p.GEX_gsm,
                real_effect=p.real_effect,real_high=p.real_high,real_low=p.real_low,p025=p.control_p025,median=p.control_median,
                p975=p.control_p975,k=p.rank_k,m=p.rank_m))
            groupc.append(dict(panel="C",version=VERSION,bank=k,omitted_donor=d,real_remaining=l.real_remaining,
                control_max=l.control_max,k=l.rank_k,m=l.rank_m,denominator_rule=l.denominator_rule))
        b.scatter(rr.loc["A","real_effect"],i,marker="D",s=27,color=ink,edgecolor="white",linewidth=.3,zorder=4)
        observed=ll.loc["A","real_remaining"]
        c.plot([ll.control_max.max(),observed],[i,i],color="#A0AAAF",lw=.85,zorder=1)
        c.scatter(observed,i,marker="D",s=27,color=ink,edgecolor="white",linewidth=.3,zorder=4)
    handles=[Line2D([0],[0],marker="D",ls="none",color=ink,label="真实签名"),
             Line2D([0],[0],marker="o",ls="none",color=blue,label="A 库对照"),
             Line2D([0],[0],marker="s",ls="none",color=orange,label="B 库对照")]
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.51,.112),ncol=3,frameon=False,fontsize=9.7,columnspacing=1.75)
    fig.text(.11,.082,"B  对照点为中位数，横线为 2.5%–97.5% 分位。P005 的真实差为 "+fmt(donors[donors.donor_id.str.endswith("P005")].iloc[0].real_effect)+
             "。",fontsize=9,color=ink)
    fig.text(.11,.048,"C  行名为被留出的供者，对照点为余下八人均值的最大值。每行两库各有 199 套。",fontsize=9,color=ink)
    write(FIG/"A_empirical_distribution.csv",src);write(FIG/"B_donor_points.csv",groupb);write(FIG/"C_leave_one_points.csv",groupc)
    fig.savefig(FIG/"R3_CRC_donor_matched_cycle.pdf")
    fig.savefig(FIG/"R3_CRC_donor_matched_cycle.png",dpi=300,facecolor="white")
    plt.close(fig)
    from print_brief import export
    export()
    with Image.open(FIG/"R3_CRC_donor_matched_cycle.png") as im:
        pixels=list(im.size);dpi=list(im.info["dpi"])
    save(CHECK/"figure.json",dict(time_beijing=now(),version=VERSION,points_A=len(src),points_B=len(groupb),points_C=len(groupc),
        inches=[8.4,7.85],pixels=pixels,dpi=dpi,Matplotlib=matplotlib.__version__,font=font.name,
        outputs=[record(f) for f in sorted(FIG.iterdir()) if f.is_file()]+[record(ROOT/"一页结论.pdf")]))
    local_event("figure_exported","All 398 ECDF points, 18 donor summaries and 18 leave-one points exported with source data.",["scientific-visualization"])
if __name__=="__main__":main()
