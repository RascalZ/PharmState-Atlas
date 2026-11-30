"""Donor-level scientific figures, with the denominators aligned to each donor row."""
from agreement import *
sys.path.append(str(EXP/"database_research_24h_20261119/inputs/plot_dependencies"))
os.environ.setdefault("MPLCONFIGDIR",str(CHK/"matplotlib"))
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib import font_manager

INK="#182d38";GRAY="#62717c";GRID="#dce4e7";TEAL="#006954";BLUE="#236498";ORANGE="#ab4e17"
STYLES={"both":("双方都选中","D",TEAL,0),"ucell_only":("仅 UCell","^",BLUE,-.17),"bcs_only":("仅 Beyondcell","s",ORANGE,.17),
       "original_ucell":("原 UCell","o","#73838c",-.31),"original_bcs":("原 Beyondcell","v","#73838c",.31)}
ORDER=list(STYLES)
def set_style():
    font=Path("C:/Windows/Fonts/msyh.ttc")
    font_manager.fontManager.addfont(str(font))
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=str(font)).get_name(),"font.size":9.2,"pdf.fonttype":42,
                         "axes.unicode_minus":False,"axes.edgecolor":"#a3afb3","text.color":INK,"xtick.color":GRAY,"ytick.color":INK,
                         "figure.facecolor":"white","savefig.facecolor":"white","axes.axisbelow":True})
def export(fig,stem):
    fig.savefig(FIG/(stem+".pdf"),metadata={"Creator":"R3 analysis","CreationDate":None,"ModDate":None})
    fig.savefig(FIG/(stem+".png"),dpi=173)
    plt.close(fig)
def style(ax):
    ax.spines[["top","right","left"]].set_visible(False);ax.tick_params(axis="y",length=0);ax.grid(axis="x",color=GRID,lw=.6)
def donor():
    v=read(FIG/"donor_figure_source.csv")
    ymap={};head={};labels={};y=0
    for s in STUDIES:
        head[s]=y;y+=1.0
        for dn in sorted(v[v.dataset_id.eq(s)].donor_id.unique()):
            short=dn.split("::")[-1]
            labels[dn]=short
            ymap[dn]=y;y+=1
        y+=.48
    fig=plt.figure(figsize=(14,16.5))
    fig.text(.055,.966,"伊立替康相对高分组与低分组的周期 RNA 差",fontsize=22,fontweight="bold")
    fig.text(.055,.943,"六项研究 · 42 个登记供者位置 · 培养物内校正 RNA 深度，供者内各可评培养物等权",fontsize=11,color=GRAY)
    handles=[Line2D([0],[0],marker=v0[1],markersize=7,mec=v0[2],mfc="white" if k.startswith("original") else v0[2],ls="",label=v0[0]) for k,v0 in STYLES.items()]
    fig.legend(handles=handles,loc="upper left",bbox_to_anchor=(.051,.934),frameon=False,ncol=5,handletextpad=.25,columnspacing=1.6)
    ax=fig.add_axes([.221,.084,.333,.802]);tab=fig.add_axes([.578,.084,.398,.802]);lab=fig.add_axes([.045,.084,.172,.802])
    for pane in [ax,tab,lab]:pane.set_ylim(y-.68,-.82)
    tab.set_xlim(-.5,4.5);lab.set_xlim(0,1);lab.axis("off");tab.axis("off")
    ax.set_xlim(-.022,.242);ax.set_xticks([0,.05,.10,.15,.20]);ax.set_yticks([]);style(ax)
    ax.axvspan(-.01,.01,color="#eaf3ef",zorder=0);ax.axvline(0,color="#56676a",lw=.9)
    ax.set_xlabel("高分减低分，164 基因平均 log1p(CP10k)",labelpad=10)
    fig.text(.579,.900,"实际入模细胞或核数   高 / 低",fontsize=11,fontweight="bold")
    for i,c in enumerate(ORDER):tab.text(i,-1.0,STYLES[c][0],ha="center",va="bottom",color=STYLES[c][2],fontsize=8,clip_on=False)
    names=["Krieger  ·  胰腺 PDO","GSE173278  ·  GBM 外植体","GSE297148  ·  HCMI 胰腺 PDO","GSE185214  ·  GBM 类器官","GSE214295  ·  胰胆管混合 PDO","GSE294559  ·  结直肠肿瘤 PDO"]
    for s,name in zip(STUDIES,names):
        h=head[s]
        for pane in [ax,lab,tab]:pane.axhspan(h-.45,h+.45,color="#e7eef0",lw=0,zorder=0)
        lab.text(.005,h,name,fontsize=9.0,fontweight="bold",va="center",clip_on=False)
        ms="单核" if s in ("GSE294559","GSE297148") else "全细胞"
        tab.text(4.35,h,ms,ha="right",va="center",fontsize=8.3,color=GRAY)
    for dn,yp in ymap.items():
        if labels[dn] in ("P005","P008"):
            for pane in [ax,lab,tab]:pane.axhspan(yp-.45,yp+.45,color="#fff1e5",lw=0,zorder=0)
        lab.text(.01,yp,labels[dn],fontsize=8.7,va="center")
        for pane in [ax,lab,tab]:pane.axhline(yp+.48,color=GRID,lw=.33,zorder=0)
    for w in v.itertuples():
        yp=ymap[w.donor_id];name,marker,color,dy=STYLES[w.comparison];orig=w.comparison.startswith("original")
        if np.isfinite(w.effect164):
            ax.scatter(w.effect164,yp+dy,s=19 if orig else 28,marker=marker,facecolors="white" if orig else color,
                       edgecolors=color,lw=.85,zorder=3 if orig else 4)
            n=f"{int(w.S)}/{int(w.R)}"
        else:n="—"
        tab.text(ORDER.index(w.comparison),yp,n,ha="center",va="center",color=GRAY if orig or n=="—" else INK,fontsize=8.4)
    fig.text(.055,.036,"每个点代表一位供者。淡绿色带为绝对差小于 0.01 的区域。横线表示该比较不可估；逐单位表保留筛选前后两端数量。",fontsize=9.5,color=GRAY)
    export(fig,"R3_irinotecan_donors")
def atac():
    v=read(FIG/"CRC_ATAC_source.csv")
    fig=plt.figure(figsize=(12.4,7.5))
    fig.text(.06,.93,"结直肠肿瘤类器官：同一批核的周期 RNA 与 E2F 样位点开放",fontsize=17,fontweight="bold")
    fig.text(.06,.883,"两法都高对都低，及两种原分组 · RNA 和可用 ATAC 片段深度同时校正",fontsize=10.5,color=GRAY)
    axs=[fig.add_axes([.112,.18,.257,.566]),fig.add_axes([.419,.18,.264,.566])]
    tab=fig.add_axes([.715,.18,.266,.566]);tab.set_xlim(-.5,2.5);tab.axis("off")
    ds=sorted(v.donor.unique());cs=["both","original_ucell","original_bcs"]
    for j,ax in enumerate(axs):
        style(ax);ax.axvline(0,color=GRAY,lw=.8);ax.set_yticks(range(9),ds if j==0 else [])
        ax.set_title(["周期 RNA","E2F 样位点开放"][j],fontweight="bold",loc="left",fontsize=12,pad=12)
        ax.set_xlabel(["高减低，平均 log1p(CP10k)","高减低，chromVAR Z"][j],labelpad=8)
        ax.set_xlim([(-.023,.22),(-.075,.57)][j])
    for p in [*axs,tab]:
        p.set_ylim(8.55,-.6)
        for i in [4,7]:p.axhspan(i-.45,i+.45,color="#fff1e5",zorder=0,lw=0)
        for i in range(9):p.axhline(i+.5,color=GRID,lw=.45,zorder=0)
    for w in v.itertuples():
        orig=w.comparison!="both"
        i=ds.index(w.donor);name,mk,color,_=STYLES[w.comparison];off=[0,-.20,.20][cs.index(w.comparison)]
        for ax,num in zip(axs,[w.same_RNA_M2,w.same_ATAC_Z_M2]):
            ax.scatter(num,i+off,marker=mk,s=35,edgecolors=color,facecolors="white" if orig else color,zorder=4,lw=1)
        tab.text(cs.index(w.comparison),i,f"{w.S}/{w.R}",fontsize=8.7,ha="center",va="center")
    for i,c in enumerate(cs):tab.text(i,-.8,STYLES[c][0],color=STYLES[c][2],fontsize=8.5,ha="center",va="bottom")
    fig.text(.719,.792,"入模核数   高 / 低",fontsize=11,fontweight="bold")
    fig.legend(handles=[Line2D([0],[0],ls="",marker=STYLES[c][1],mec=STYLES[c][2],mfc=TEAL if c=="both" else "white",label=STYLES[c][0]) for c in cs],
              loc="upper left",bbox_to_anchor=(.054,.858),ncol=3,frameon=False)
    fig.text(.06,.070,"P005 的周期 RNA 差接近零，开放差为正。P008 的周期 RNA 差为正，开放差略负。两种测量共享核和供者。",fontsize=9.8,color=GRAY)
    export(fig,"S_CRC_same_nucleus")
if __name__=="__main__":
    set_style();donor();atac()
    save(CHK/"figure_export.json",{"software":matplotlib.__version__,"font":"Microsoft YaHei",
       "artifacts":[receipt(p) for p in sorted(FIG.iterdir()) if p.is_file()]})
    event("donor_plots","42 donor rows and all nine joint CRC rows drawn with actual high/low denominators",["scientific-visualization"])
