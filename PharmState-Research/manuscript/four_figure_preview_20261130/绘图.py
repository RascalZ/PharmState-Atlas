# Academic Figure Skill asset confirmation, commit 1df9940
# Fig2 and Fig5 retain the archived project's donor ranges, intervals and denominators.
# S16A adapts heatmap/plot_comparison.py's annotated cells and luminance rule for NES.
# S16B uses an exact empirical step function, with each of 199 pairs per family.
# S17 uses the grey within-donor connectors of PairedBoxScatter1, with named donor rows.
# The templates' benchmark normalization, time series and simulated t test do not
# describe these quantities. All panels below use archived scientific measurements.
from pathlib import Path
import hashlib
import json
import platform

import matplotlib as mpl
mpl.use("Agg")
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans"],
    "font.size": 8,
    "axes.titlesize": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 8,
    "figure.titlesize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.6,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "legend.frameon": False,
})
CATEGORICAL = ["#2166AC", "#B2182B", "#1B7837", "#F1A340", "#762A83", "#666666"]
CATEGORICAL_EXTENDED = [
    "#2166AC", "#B2182B", "#1B7837", "#F1A340", "#762A83", "#666666",
    "#4393C3", "#D6604D", "#5AAE61", "#B35806", "#9970AB", "#999999",
]
DIVERGING   = ["#2166AC", "#F7F7F7", "#B2182B"]
SEQUENTIAL  = ["#F7FBFF", "#6BAED6", "#08306B"]
ACCENT_RED  = "#B2182B"
GREY        = "#999999"
BLACK       = "#222222"

mpl.rcParams.update({
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.bbox": "tight",
    "savefig.dpi": 300,
})

import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
MAIN2 = ROOT / 'manuscript/author_proof_20261124/work/figures/sources'
MAIN5 = ROOT / 'manuscript/author_proof_four_figures_20261124/work/figures'
TAX = ROOT / 'exploration/pdac_r4_source_matched_controls_20261106/tables'
CRC = ROOT / 'exploration/r3_irinotecan_crc_multiome_20261120/figures'
W = 183
BLUE, WINE = CATEGORICAL[:2]
INK, TEXT, SLATE, RULE = '#172e40', '#263f4c', '#506570', '#c7d2d8'
METH = {'ucell_signed':'UCell', 'bcs':'Beyondcell'}
DRUG = {'paclitaxel':'紫杉醇','5-fu':'5-FU','erlotinib':'厄洛替尼','gemcitabine':'吉西他滨',
        'irinotecan':'伊立替康','oxaliplatin':'奥沙利铂'}
ENDPOINT = {'proliferation_inhibition_AUC':'增殖抑制', 'death_AUC':'细胞死亡'}
for face in ('msyh.ttc','msyhbd.ttc'):
    font_manager.fontManager.addfont(str(Path('C:/Windows/Fonts')/face))
mpl.rcParams.update({'font.family':['Microsoft YaHei','Arial','DejaVu Sans'],
                     'text.color':INK, 'axes.labelcolor':TEXT, 'axes.edgecolor':SLATE,
                     'xtick.color':SLATE,'ytick.color':SLATE, 'axes.unicode_minus':True,
                     'figure.facecolor':'white','savefig.facecolor':'white',
                     'svg.hashsalt':'ODRP-review-20261130','savefig.bbox':None})
checks = {}
source_ids = {}


def load(path):
    frame = pd.read_csv(path, encoding='utf-8-sig')
    source_ids[path.relative_to(ROOT).as_posix()] = {
        'rows':len(frame), 'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    return frame


def number(x, digits=3):
    return f'{x:.{digits}f}'.replace('-', '−')


def page(height, tag, title, subtitle):
    fig = plt.figure(figsize=(W/25.4, height/25.4))
    fig.page_height = height
    label(fig, 4, 5.2, tag, 10, BLUE, 'bold')
    label(fig, 4, 12.6, title, 13.2, INK, 'bold')
    label(fig, 4, 19.3, subtitle, 8, SLATE)
    rule(fig, 23.4)
    return fig


def label(fig,x,y,s,size=8,color=TEXT,weight='normal',ha='left'):
    return fig.text(x/W,1-y/fig.page_height,s,fontsize=size,color=color,weight=weight,
                    va='center',ha=ha)


def rule(fig,y,left=4,right=179):
    fig.add_artist(Line2D([left/W,right/W],[1-y/fig.page_height]*2,
                          transform=fig.transFigure,lw=.55,color=RULE))


def panel(fig,letter,title,x,y):
    label(fig,x,y,letter,10.2,BLUE,'bold')
    label(fig,x+5.8,y,title,9.3,INK,'bold')


def axes(fig,x,top,width,height):
    return fig.add_axes([x/W,1-(top+height)/fig.page_height,width/W,height/fig.page_height])


def xticks(ax,values,labels=None):
    ax.set_xticks(values,labels if labels is not None else [f'{v:g}'.replace('-','−') for v in values])
    ax.tick_params(axis='x',length=2.4,pad=2.4,labelsize=7)


def rowscale(ax,count,limits,ticks):
    ax.set_ylim(count-.5,-.5)
    ax.set_xlim(*limits)
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)
    xticks(ax,ticks)


def reference(ax):
    ax.axvline(0,color='#73818a',lw=.72,ls=(0,(2.4,2.5)),zorder=0)


def rowlabels(ax,labels):
    ax.set_yticks(range(len(labels)),labels)
    ax.tick_params(axis='y',labelsize=7.5,length=0,pad=4)


def dot(ax,x,y,col=BLUE,marker='o',filled=True,size=4.3):
    ax.plot(x,y,marker=marker,linestyle='none',ms=size,mec=col,mew=.9,
            mfc=col if filled else 'white',zorder=4)


def interval(ax,lo,center,hi,y,col=BLUE,marker='o',filled=True):
    assert lo<=center<=hi
    ax.plot([lo,hi],[y,y],color=col,lw=1.12,solid_capstyle='round',zorder=2)
    dot(ax,center,y,col,marker,filled)


def legend_symbol(fig,x,y,word,color,marker,filled):
    fig.add_artist(Line2D([x/W],[1-y/fig.page_height], transform=fig.transFigure,
        linestyle='none',marker=marker,markersize=4.3,mew=.9,mec=color,mfc=color if filled else 'white'))
    label(fig,x+2.6,y,word,7.4)


def save(fig,name):
    # The fixed page extent preserves identical print width for all four figures.
    for ext in ['pdf','png']:
        fig.savefig(OUT/f'{name}.{ext}',dpi=300,
                    metadata={'Title':name, 'Creator':'ODRP figure review'} if ext=='pdf' else None)
    plt.close(fig)


def figure2():
    methods,pairs,gene,controls,assay = [load(MAIN2/f'R2-S1_{s}.csv') for s in
        ['A_methods','B_source_pairs','B_gene_effect_note','C_control_pairs','D_measured_AUC']]
    assert (len(methods),len(pairs),len(gene),len(controls),len(assay))==(11,10,1,2,2)
    assert all(t.n_PDO.eq(12).all() for t in (methods,pairs,assay))
    assert methods.primary.sum()==6 and assay.n_drugs.eq(6).all()
    fig=page(217,'主图 2','两种紫杉醇签名选入高分组的细胞重合有限',
             'Krieger 胰腺癌类器官队列  ·  12 位供者，每人 1 株  ·  高分组为株内评分严格高于第 75 百分位数的细胞')
    panel(fig,'A','同一种药物换用签名来源，高分细胞有多少重合？',4,29)
    pair_order=['sig-21250','sig-21305','sig-20902','sig-21081','sig-21340']
    a=pairs.set_index(['signature_id','method'])
    for method,x in [('UCell',63),('Beyondcell',124)]:
        label(fig,x+23,36,method,8.3,INK,'bold','center')
        ax=axes(fig,x,39,48,26)
        rowscale(ax,5,(0,.42),[0,.1,.2,.3,.4])
        ax.axhspan(-.47,.47,color='#eef4f9',zorder=-2)
        for i,k in enumerate(pair_order):
            r=a.loc[k,method]
            if x==63:
                yy=39+26*(i+.5)/5
                label(fig,6,yy,DRUG[r.drug],7.7,INK,'bold' if i==0 else 'normal')
                label(fig,27,yy,f'{r.primary_source} / {r.source}',7.3,SLATE)
            col=BLUE if i==0 else SLATE
            interval(ax,r.S_jaccard_min,r.S_jaccard_median,r.S_jaccard_max,i,col)
            if i==0 and method=='Beyondcell':
                ax.annotate(number(r.S_jaccard_median),(r.S_jaccard_max,0),
                            xytext=(4,0),textcoords='offset points',va='center',size=8,color=BLUE,weight='bold')
    label(fig,6,36,'药物',7.3,SLATE,'bold')
    label(fig,27,36,'签名来源',7.3,SLATE,'bold')
    label(fig,4,73.3,'高组 Jaccard 系数＝两高组交集 / 并集。点为供者中位数，横线为 12 位供者的最小至最大值。',7.5)
    g=gene.iloc[0]
    assert g.n_common_genes==16249 and np.isclose(g.rho_logFC,-.4582614263)
    label(fig,4,79.0,f'固定 Beyondcell，紫杉醇两种分组的 {g.n_common_genes:,} 个共同基因表达效应秩相关为 {number(g.rho_logFC)}。',8,BLUE,'bold')
    rule(fig,84)
    panel(fig,'B','固定 11 条签名，比较 UCell 与 Beyondcell 的细胞分组',4,90)
    label(fig,6,97,'药物',7.3,SLATE,'bold')
    label(fig,27,97,'签名来源',7.3,SLATE,'bold')
    for pref,title,x in [('rho','细胞分数秩相关（ρ）',63),('S_jaccard','高组 Jaccard 系数',124)]:
        label(fig,x+24,97,title,8,INK,'bold','center')
        ax=axes(fig,x,100,48,49)
        rowscale(ax,11,(0,1),[0,.25,.5,.75,1])
        for i,r in methods.iterrows():
            if i and r.drug!=methods.iloc[i-1].drug:
                ax.axhline(i-.5,color=RULE,lw=.33,zorder=0)
            if pref=='rho':
                yy=100+49*(i+.5)/11
                if i==0 or r.drug!=methods.iloc[i-1].drug:
                    label(fig,6,yy,DRUG[r.drug],7.7)
                label(fig,27,yy,r.source+(' *' if r.primary else ''),7.3,SLATE)
            interval(ax,r[pref+'_min'],r[pref+'_median'],r[pref+'_max'],i,SLATE)
    label(fig,4,157,'* 各药预设主签名。两个指标均显示供者中位数及最小至最大值。',7.4)
    rule(fig,163)
    panel(fig,'C','匹配对照达到紫杉醇阈值的比例',4,170)
    panel(fig,'D','六药评分与实测增殖抑制 AUC',96,170)
    label(fig,4,177,'阈值取 16 项真实 NES 的最小值 1.3663',7.2,SLATE)
    label(fig,96,177,'每药先算 12 株相关，再对六药等权平均',7.2,SLATE)
    ax=axes(fig,36,182,49,14)
    rowscale(ax,2,(0,60),[0,20,40,60])
    for i,r in controls.iterrows():
        yy=182+14*(i+.5)/2
        label(fig,4,yy,['表达与检出','再匹配周期相关性'][i],7.2)
        interval(ax,100*r.MC95_lower_observed,100*r.observed_exceedance_fraction,100*r.MC95_upper_observed,i,BLUE)
        ax.annotate(f'{r.n_observed_at_least_real}/{r.B}',(100*r.MC95_upper_observed,i),xytext=(3,0),
                    textcoords='offset points',va='center',size=6.8)
    ax=axes(fig,121,182,56,14)
    rowscale(ax,2,(-.5,.5),[-.5,0,.5])
    reference(ax)
    for i,r in assay.iterrows():
        label(fig,96,182+14*(i+.5)/2,METH[r.method],7.2)
        interval(ax,r.ci95_low,r.mean_spearman_rho,r.ci95_high,i,SLATE)
        ax.annotate(number(r.mean_spearman_rho),(r.mean_spearman_rho,i),xytext=(1,3.6),
                    textcoords='offset points',va='bottom',ha='center',size=6.7)
    label(fig,60.5,205,'达标比例（%）',7.3,TEXT,'normal','center')
    label(fig,149,205,'六药平均 Spearman ρ',7.3,TEXT,'normal','center')
    label(fig,4,212,'横线为达标比例的 95% 蒙特卡洛区间。',7.3,SLATE)
    label(fig,96,212,'横线为描述性 95% 供者重抽样区间。',7.3,SLATE)
    checks['Fig2']={'source_pairs':len(pairs),'signatures':len(methods),'common_genes':int(g.n_common_genes),
                   'paclitaxel_jaccard':a.loc[('sig-21250','Beyondcell'),'S_jaccard_median'],
                   'gene_effect_rho':g.rho_logFC,'controls':controls.n_observed_at_least_real.tolist(),
                   'six_drug_means':assay.mean_spearman_rho.tolist()}
    save(fig,'Fig2')


def figure5():
    state=load(MAIN5/'Fig4ABCD_source.csv')
    lines=load(MAIN5/'Fig4EF_source.csv')
    assoc=load(MAIN5/'Fig4G_source.csv')
    assert state.apoptosis_genes.eq(159).all() and lines.pdo_id.nunique()==11 and lines.exposure_hours.eq(72).all()
    assert len(assoc)==4 and assoc.n_donors.eq(11).all() and assoc.bootstrap_valid.eq(20000).all()
    fig=page(245,'主图 5','奥沙利铂高分组的三程序共低状态与同株药物反应',
        '三程序共低指同一细胞或核的间质样、缺氧与凋亡评分均低于相应的株内第 25 百分位阈值')
    label(fig,4,29,'培养物内的三程序共低比例',10.6,INK,'bold')
    label(fig,4,35,'159 基因凋亡程序  ·  横线连接同一供者的高、低分组',7.7,SLATE)
    legend_symbol(fig,124,34.8,'签名高组',BLUE,'o',True)
    legend_symbol(fig,149,34.8,'签名低组',SLATE,'D',False)
    panel_counts={}
    for letter,x,top,h,group,method in [('A',4,48,38,'Krieger','UCell'),('B',94,48,38,'Krieger','Beyondcell'),
                                      ('C',4,102,15,'HCMI','UCell'),('D',94,102,15,'HCMI','Beyondcell')]:
        data=state.loc[state.panel.eq(letter)].sort_values('plot_donor')
        ok=data.status.eq('ESTIMABLE_ACTUAL')
        panel_counts[letter]=[int(ok.sum()),len(data)]
        panel(fig,letter,f'{group}  ·  {method}  ·  {ok.sum()}/{len(data)} 位可评',x,top-5)
        ax=axes(fig,x+13,top,69,h)
        rowscale(ax,len(data),(-1,27),[0,5,10,15,20,25])
        rowlabels(ax,data.plot_donor.tolist())
        for i,r in enumerate(data.itertuples()):
            if r.status!='ESTIMABLE_ACTUAL':
                assert r.plot_donor=='p003' and letter=='A'
                ax.text(1,i,'共同支持不足',fontsize=6.3,color=SLATE,va='center')
                continue
            high,low=r.S_fraction*100,r.R_fraction*100
            assert np.isclose(high,100*r.events_S/r.n_S) and np.isclose(low,100*r.events_R/r.n_R)
            ax.plot([low,high],[i,i],lw=.85,c='#a8b8c0')
            dot(ax,high,i,BLUE,'o',True,3.5)
            dot(ax,low,i,SLATE,'D',False,3.35)
            if r.plot_flag=='H0':
                ax.text(25.8,i,'†',ha='center',va='center',color=SLATE,size=7)
    label(fig,91.5,125,'三程序共低的细胞或核（%）',7.6,TEXT,'normal','center')
    label(fig,4,131.3,'† 一组零事件，保留实际比例。HCMI 的 0110 为腺癌，未另特指。',7.1,SLATE)
    rule(fig,136)
    label(fig,4,142,'同株药敏与共低比例差的关联',10.6,INK,'bold')
    label(fig,4,148,'158 基因凋亡程序（去除 GPX1） ·  Krieger 共同可评的 11 株，72 小时单药 AUC',7.5,SLATE)
    legend_symbol(fig,129,148,'UCell',BLUE,'o',True)
    legend_symbol(fig,149,148,'Beyondcell',WINE,'s',False)
    for letter,x,(key,title) in zip(('E','F'),(4,94),ENDPOINT.items()):
        panel(fig,letter,title+' AUC',x,155)
        ax=axes(fig,x+13,160,66,20)
        ax.set_xlim(-2.5,26.5)
        xticks(ax,[0,5,10,15,20,25])
        yt=[0,.1,.2,.3] if letter=='E' else [-.1,-.05,0,.05,.1]
        ax.set_yticks(yt)
        ax.set_ylim((-.025,.32) if letter=='E' else (-.115,.115))
        ax.tick_params(axis='y',length=2,pad=2,labelsize=6.9)
        ax.axhline(0,lw=.5,color=RULE)
        for _,r in lines.iterrows():
            u,b,y=r.ucell_signed_difference_pp,r.bcs_difference_pp,r[key]
            assert ax.get_ylim()[0]<=y<=ax.get_ylim()[1]
            ax.plot([u,b],[y,y],lw=.62,c='#a8b8c0')
            dot(ax,b,y,WINE,'s',False,4.1)
            dot(ax,u,y,BLUE,'o',True,2.5)
    label(fig,91.5,188,'共低比例差（签名高组减低组，百分点）',7.6,TEXT,'normal','center')
    panel(fig,'G','四项相关的描述性 95% 供者重抽样区间均跨零',4,197)
    ax=axes(fig,59,203,69,25)
    rowscale(ax,4,(-1,1),[-1,-.5,0,.5,1])
    reference(ax)
    by=assoc.set_index(['endpoint','method'])
    for i,(endpoint,method) in enumerate((e,m) for e in ENDPOINT for m in METH):
        r=by.loc[endpoint,method]
        rho=float(lines[method+'_difference_pp'].rank().corr(lines[endpoint].rank()))
        assert np.isclose(rho,r.rho) and r.bootstrap_95_lower<0<r.bootstrap_95_upper
        y=203+25*(i+.5)/4
        label(fig,5,y,ENDPOINT[endpoint]+'   ·   '+METH[method],7.6)
        u=method=='ucell_signed'
        interval(ax,r.bootstrap_95_lower,r.rho,r.bootstrap_95_upper,i,BLUE if u else WINE,'o' if u else 's',u)
        label(fig,132,y,f'{number(r.rho)}   [{number(r.bootstrap_95_lower)}, {number(r.bootstrap_95_upper)}]',7.25)
    label(fig,93.5,236.5,'Spearman ρ',7.6,TEXT,'normal','center')
    label(fig,4,241,'E、F 的连线连接同一株的两种算法估计。G 按供者整块重抽样 20,000 次。',7.1,SLATE)
    assert list(panel_counts.values())==[[11,12],[12,12],[4,4],[4,4]]
    checks['Fig5']={'evaluable_by_panel':panel_counts,'common_donors':len(lines),'intervals_crossing_zero':4,
                    'bootstrap_replicates':20000,'hold':state.loc[state.status.ne('ESTIMABLE_ACTUAL'),'plot_donor'].tolist()}
    save(fig,'Fig5')

def figure_s16():
    pathways=load(TAX/'all_primary_target_pathways.csv')
    nulls=load(TAX/'paired_reference_endpoints.csv')
    primary=pathways.loc[pathways.pair_id.eq('real')].copy()
    keys=['study','method','mode','pathway']
    assert len(primary)==16 and not primary.duplicated(keys).any()
    scores=primary.set_index(keys).NES
    threshold=float(scores.min())
    assert np.isclose(nulls.loc[nulls.family.eq('real'),'T_min_NES'].item(),threshold)
    replay=pathways.groupby('pair_id').NES.agg(['min','count'])
    assert len(replay)==399 and replay['count'].eq(16).all()
    assert np.allclose(replay['min'],nulls.set_index('pair_id').T_min_NES.reindex(replay.index))
    assert nulls.complete_primary.all() and nulls.n_primary_values.eq(16).all()
    fig=page(139,'补图 S16','两种紫杉醇签名的高分组均富集细胞周期通路',
        'Krieger 队列的 12 株胰腺癌类器官  ·  两个签名来源 × 两种评分算法 × 两种基因背景 × 两条通路')
    panel(fig,'A','16 项真实签名富集结果',4,31)
    panel(fig,'B','匹配基因表的最小 NES 分布',100,31)
    label(fig,4,38.5,'每格为一个有符号 NES，深色表示数值较高。',7.2,SLATE)
    label(fig,100,38.5,'每条曲线含 199 对匹配基因表。',7.2,SLATE)
    for x,lab in [(4,'来源'),(19,'算法'),(42,'基因背景'),(67.9,'E2F'),(84,'G2M')]:
        label(fig,x,47,lab,7.1,INK,'bold','center' if x>=60 else 'left')
    cmap=LinearSegmentedColormap.from_list('nes',SEQUENTIAL)
    norm=Normalize(1.25,4)
    cell_x,cell_w,cell_h=60.0,16.0,6.6
    rows=[(source,method,mode) for source in ['CTRP','PRISM'] for method in ['ucell_signed','bcs']
          for mode in ['full','remove_input_union']]
    for i,(source,method,mode) in enumerate(rows):
        y=50+i*cell_h+(2 if i>=4 else 0)
        if i in (0,4):label(fig,4,y+cell_h/2,source,7.7,BLUE,'bold')
        if i%2==0:label(fig,19,y+cell_h/2,METH[method],7.15)
        label(fig,42,y+cell_h/2,'完整' if mode=='full' else '去输入',7.15)
        for j,path in enumerate(['HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT']):
            v=scores.loc[source,method,mode,path]
            col=cmap(norm(v))
            x=cell_x+j*cell_w
            patch=Rectangle((x/W,1-(y+cell_h)/fig.page_height),cell_w/W,cell_h/fig.page_height,
                  transform=fig.transFigure,facecolor=col,edgecolor='white',linewidth=.7,zorder=1)
            fig.add_artist(patch)
            dark=.299*col[0]+.587*col[1]+.114*col[2]<.53
            label(fig,x+cell_w/2,y+cell_h/2,number(v,3),7.7,'white' if dark else INK,
                  'bold' if np.isclose(v,threshold) else 'normal','center')
            if np.isclose(v,threshold):
                fig.add_artist(Rectangle(((x+.28)/W,1-(y+cell_h-.28)/fig.page_height),
                                 (cell_w-.56)/W,(cell_h-.56)/fig.page_height,transform=fig.transFigure,
                                 facecolor='none',edgecolor=WINE,linewidth=1.25,zorder=2))
    label(fig,4,111.5,'红框标示 16 项中的最低值。',7.4,WINE,'bold')
    ax=axes(fig,112,54,64,39)
    ax.set_xlim(-4.15,3.0)
    ax.set_ylim(0,1.055)
    xticks(ax,[-4,-3,-2,-1,0,1,2,3])
    ax.set_yticks([0,.25,.5,.75,1],['0','25','50','75','100'])
    ax.tick_params(axis='y',length=2.5,pad=2,labelsize=7)
    ax.set_ylabel('累计比例（%）',fontsize=7.1,labelpad=1)
    ax.set_xlabel('每对基因表的最小 NES',fontsize=7.2,labelpad=2.5)
    ax.axvline(threshold,color=WINE,ls=(0,(2.5,2)),lw=1.05)
    counts=[]
    for family,col,ls in [('expression_matched',BLUE,'-'),('cycle_matched',SLATE,(0,(4,2)))]:
        vals=np.sort(nulls.loc[nulls.family.eq(family),'T_min_NES'].to_numpy())
        assert vals.size==199 and np.isfinite(vals).all()
        counts.append(int((vals>=threshold).sum()))
        ax.step(np.r_[ax.get_xlim()[0],vals,ax.get_xlim()[1]],np.r_[0,np.arange(1,200)/199,1],
                where='post',color=col,lw=1.42,linestyle=ls)
    assert counts==[4,78]
    for y,col,ls,word in [(44.2,BLUE,'-','表达量与检出率匹配'),(49.1,SLATE,(0,(4,2)),'再匹配周期相关性')]:
        fig.add_artist(Line2D([112/W,119/W],[1-y/139]*2,transform=fig.transFigure,color=col,lw=1.4,ls=ls))
        label(fig,121,y,word,7.0)
    label(fig,100,111.5,f'红虚线为真实阈值 {threshold:.4f}。',7.4,WINE,'bold')
    rule(fig,116)
    label(fig,4,122,'匹配表达量与检出率时，4/199 对（2.0%）达到真实阈值。再匹配周期相关性后为 78/199 对（39.2%）。',8,INK,'bold')
    label(fig,4,128.2,'E2F 和 G2M 分别指 Hallmark E2F targets 与 G2M checkpoint。去输入指剔除其余九条签名及当次两条签名的输入基因并集。',7.15,SLATE)
    label(fig,4,133.9,'每对基因表与真实签名使用相同的 16 项组合，以其中最低的 NES 判定是否达标。',7.15,SLATE)
    checks['S16']={'real_combinations':len(primary),'min_NES':threshold,'all_399_minima_replayed':True,
                   'control_pairs_each':199,'counts_at_or_above':counts}
    save(fig,'FigS16')


def figure_s17():
    data=load(CRC/'R3_B_tumour_normal_irinotecan_source.csv')
    main=data.loc[data.cycle_genes.eq(164)].copy()
    assert len(main)==18 and main.pair_is_estimable.all()
    assert not main.duplicated(['donor','method']).any() and main.donor.nunique()==9
    assert np.allclose(main.delta_tumor-main.delta_normal,main.delta_tumor_minus_normal)
    fig=page(136,'补图 S17','伊立替康高分组的周期表达差同时见于肿瘤和邻近正常类器官',
       'GSE294559 结直肠队列  ·  9 位供者，每人各 1 株肿瘤与邻近正常 PDO  ·  两种算法分别在每株内分组')
    legend_symbol(fig,6,31,'肿瘤 PDO',WINE,'o',True)
    legend_symbol(fig,32.5,31,'邻近正常 PDO',BLUE,'D',False)
    label(fig,72,31,'每条线连接同一供者，横轴为签名高组减低组的周期 RNA 差。',7.5,SLATE)
    stats={}
    for letter,(m,method),x in zip(('A','B'),METH.items(),(4,95)):
        d=main.loc[main.method.eq(m)].sort_values('donor')
        assert len(d)==9
        panel(fig,letter,method,x,42)
        mean=d.delta_tumor_minus_normal.mean()
        normal_count=int(d.delta_normal.gt(0).sum())
        tumor_count=int(d.delta_tumor.gt(0).sum())
        assert (normal_count,tumor_count)==(9,8)
        label(fig,x,49,f'供者等权的肿瘤减正常平均差  {number(mean)}',7.85,INK,'bold')
        ax=axes(fig,x+13,54.5,68,41)
        rowscale(ax,9,(-.018,.184),[0,.05,.10,.15])
        ax.set_xticklabels(['0','0.05','0.10','0.15'])
        rowlabels(ax,d.donor.to_list())
        reference(ax)
        for i,r in enumerate(d.itertuples()):
            assert ax.get_xlim()[0]<min(r.delta_tumor,r.delta_normal)<=max(r.delta_tumor,r.delta_normal)<ax.get_xlim()[1]
            ax.plot([r.delta_tumor,r.delta_normal],[i,i],lw=1.0,color='#a4b5be')
            dot(ax,r.delta_normal,i,BLUE,'D',False,5.1)
            dot(ax,r.delta_tumor,i,WINE,'o',True,3.7)
        stats[method]={'donor_pairs':len(d),'tumor_positive':tumor_count,'normal_positive':normal_count,
                       'donor_mean_tumor_minus_normal':mean}
    label(fig,91.5,105,'深度校正的周期 RNA 差（164 个基因的平均 log1p(CP10k)）',8,TEXT,'normal','center')
    rule(fig,112)
    label(fig,4,119,'两种算法下，邻近正常侧均有 9/9 位供者高组周期 RNA 较高，肿瘤侧均为 8/9。',8.4,INK,'bold')
    label(fig,4,125.4,'P005 的肿瘤侧差值接近零且略低于零。两种材料使用各自的扩增培养基，',7.5,SLATE)
    label(fig,4,131,'同一细胞类型内具备配对支持的供者为 0/9，细胞组成对材料间差异的贡献仍无法分离。',7.5,SLATE)
    checks['S17']=stats
    save(fig,'FigS17')


if __name__=='__main__':
    figure2()
    figure5()
    figure_s16()
    figure_s17()
    receipt={'manuscript':'paclitaxel_results_20261130/作者审定稿.docx',
             'skill_commit':'1df9940dd01ac939f072b12fe28d6353b79b90f9',
             'runtime':{'python':platform.python_version(),'matplotlib':mpl.__version__,
                        'pandas':pd.__version__,'numpy':np.__version__},
             'source_files_relative_to_repair':source_ids,'data_checks':checks}
    (OUT/'数值核对.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')


