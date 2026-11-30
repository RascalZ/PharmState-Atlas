# Academic Figure Skill asset confirmation (upstream 1df9940).
# Fig 2A,C,D and 5G: forest geometry with observed ranges or archived intervals.
# Fig 2B and S16A: adapt heatmap/plot_comparison.py annotated cells and
# contrast-aware foreground. Input values remain on their scientific scales.
# Fig 5A-F: donor-paired endpoints and line-level AUC plots.
# Color mapping follows the approved RawSci-Bench reference palette.
from pathlib import Path
import json
import hashlib
import subprocess

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd

PACKAGE = Path(__file__).resolve().parents[2]
OUT = PACKAGE/'Main figures'
OUT.mkdir(exist_ok=True)
ROOT = PACKAGE.parents[1]
OLD = ROOT/'manuscript/four_figure_preview_20261130'
receipt = json.loads((OLD/'数值核对.json').read_text(encoding='utf-8'))
SRC = receipt['source_files_relative_to_repair']
OUTCOMES = {'proliferation_inhibition_AUC':'Proliferation inhibition', 'death_AUC':'Cell death'}
METHODS = {'ucell_signed':'UCell', 'bcs':'Beyondcell'}
DRUG = {'5-fu':'Fluorouracil','erlotinib':'Erlotinib','gemcitabine':'Gemcitabine',
        'irinotecan':'Irinotecan','oxaliplatin':'Oxaliplatin','paclitaxel':'Paclitaxel'}
INK, GREY, RULE = '#20191D', '#554F4C', '#D8D1CA'
BLUE, TERRA = '#4A7BB3', '#C3634A'
GOLD, DARK_GOLD = '#DEBC63', '#92743E'
LIGHT = '#BEB3AD'
PLUM_SCALE = LinearSegmentedColormap.from_list('plum', ['#F8D8F0','#E09CCF','#682C5F'])
W = 183
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','Liberation Sans'],
  'font.size':8,'axes.labelsize':8,'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7,
  'legend.fontsize':8,'figure.titlesize':9,'axes.spines.top':False,'axes.spines.right':False,
  'axes.linewidth':.6,'xtick.direction':'out','ytick.direction':'out','xtick.major.width':.6,
  'ytick.major.width':.6,'legend.frameon':False,'text.color':INK,'axes.labelcolor':INK,
  'axes.edgecolor':GREY,'xtick.color':GREY,'ytick.color':GREY,'pdf.fonttype':42,
  'svg.fonttype':'none','savefig.dpi':300,'svg.hashsalt':'en-20261130','figure.facecolor':'white'})
seen = {}


def read(name):
    rel, = [k for k in SRC if k.endswith('/'+name)]
    path = ROOT/rel
    h = hashlib.sha256(path.read_bytes()).hexdigest()
    assert h == SRC[rel]['sha256'], path
    df = pd.read_csv(path, encoding='utf-8-sig')
    assert len(df) == SRC[rel]['rows']
    seen[name] = {'rows':len(df),'sha256':h}
    return df


def page(height,id,title,context):
    f=plt.figure(figsize=(W/25.4,height/25.4))
    f.height=height
    text(f,4,5,id,8.3,BLUE,'bold')
    text(f,4,12.6,title,13,INK,'bold')
    text(f,4,19.5,context,8,GREY)
    return f


def text(f,x,y,s,size=8,color=INK,weight='normal',align='left'):
    return f.text(x/W,1-y/f.height,s,fontsize=size,color=color,weight=weight,
                  ha=align,va='center',linespacing=1.13)


def panel(f,x,y,letter,title):
    text(f,x,y,letter,10.8,BLUE,'bold')
    text(f,x+5.3,y,title,9.2,INK,'bold')


def axmm(f,x,y,w,h):
    return f.add_axes([x/W,1-(y+h)/f.height,w/W,h/f.height])


def key(f,x,y,word,color,marker,filled=True):
    f.add_artist(Line2D([x/W],[1-y/f.height],transform=f.transFigure,ls='none',marker=marker,
                       ms=4.4,mfc=color if filled else 'white',mec=color,mew=.9))
    text(f,x+2.6,y,word,7.4)


def dot(ax,x,y,col=BLUE,mark='o',fill=True,size=4):
    ax.plot(x,y,ls='none',marker=mark,ms=size,mew=.9,mec=col,mfc=col if fill else 'white',zorder=4)


def interval(ax,low,mid,high,y,col=BLUE,mark='o',fill=True):
    assert low<=mid<=high
    ax.plot([low,high],[y,y],c=col,lw=1.12,solid_capstyle='round',zorder=2)
    dot(ax,mid,y,col,mark,fill)


def format_ax(ax):
    ax.tick_params(length=2.5,pad=2.5)
    ax.set_axisbelow(True)


def row_ax(ax,n,xlim,xticks):
    format_ax(ax)
    ax.set_ylim(n-.5,-.5)
    ax.set_xlim(xlim)
    ax.set_xticks(xticks)
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)


def zero(ax):
    ax.axvline(0,c='#93897F',ls=(0,(2.3,2.3)),lw=.7,zorder=1)


def cell(f,x,y,w,h,value,norm,lines,min_cell=False):
    col=PLUM_SCALE(norm(value))
    f.add_artist(Rectangle((x/W,1-(y+h)/f.height),w/W,h/f.height,transform=f.transFigure,
                           facecolor=col,edgecolor='white',linewidth=.6))
    # WCAG relative luminance for legible small text on plum tiles.
    rgb = np.asarray(col[:3])
    linear = np.where(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055) ** 2.4)
    luminance = float(linear @ np.array([.2126, .7152, .0722]))
    ink_linear = ((np.array([32, 25, 29]) / 255 + .055) / 1.055) ** 2.4
    ink_luminance = float(ink_linear @ np.array([.2126, .7152, .0722]))
    fg = 'white' if 1.05 / (luminance + .05) >= (luminance + .05) / (ink_luminance + .05) else INK
    if len(lines)==1:
        text(f,x+w/2,y+h/2,lines[0],8.8,fg,'bold' if min_cell else 'normal','center')
    else:
        text(f,x+w/2,y+h*.33,lines[0],7.8,fg,'bold','center')
        text(f,x+w/2,y+h*.76,lines[1],5.9,fg,'normal','center')
    if min_cell:
        f.add_artist(Rectangle(((x+.27)/W,1-(y+h-.27)/f.height),(w-.54)/W,(h-.54)/f.height,
                               transform=f.transFigure,fill=False,edgecolor=INK,linewidth=1.1))


def signed(v,d=3):
    return f'{v:.{d}f}'.replace('-','−')


def save(f,name):
    # Use the print canvas as the bounding box so all four pages stay double-column width.
    f.canvas.draw()
    renderer=f.canvas.get_renderer()
    for t in f.texts:
        b=t.get_window_extent(renderer)
        assert b.x0>=0 and b.x1<=f.bbox.width and b.y0>=0 and b.y1<=f.bbox.height, t.get_text()
    for ext in ('pdf','png'):
        f.savefig(OUT/(name+'.'+ext),dpi=300,metadata={'Title':name} if ext=='pdf' else None)
    plt.close(f)


def fig2():
    met,pair,g,ctrl,auc = [read('R2-S1_'+k+'.csv') for k in
        ['A_methods','B_source_pairs','B_gene_effect_note','C_control_pairs','D_measured_AUC']]
    f=page(211,'Figure 2','Paclitaxel signatures show limited overlap among high-scoring cells',
           'Krieger cohort   ·   12 pancreatic ductal adenocarcinoma organoid lines from 12 donors')
    panel(f,92,31,'B','High-score overlap across sources')
    panel(f,4,31,'A','Agreement between scoring methods')
    text(f,92,37.2,'Jaccard index within each organoid line',7.8,GREY)
    text(f,4,37.2,'Values are donor medians, with minima and maxima below.',7.4,GREY)
    key(f,93.5,45,'UCell',BLUE,'o')
    key(f,115,45,'Beyondcell',TERRA,'s')
    pairs=pair.set_index(['signature_id','method'])
    order=['sig-21250','sig-21305','sig-20902','sig-21081','sig-21340']
    ax=axmm(f,125,51,48,60)
    row_ax(ax,5,(-.01,.455),[0,.1,.2,.3,.4])
    ax.axhspan(-.48,.47,color='#F6F1F3',zorder=-1)
    for i,sig in enumerate(order):
        base=pairs.loc[(sig,'UCell')]
        y=51+(i+.5)*12
        text(f,92,y-1.7,DRUG[base.drug],7.9,INK,'bold' if i==0 else 'normal')
        text(f,92,y+2.4,base.primary_source+' / '+base.source,6.9,GREY)
        for method,dy,color,mark,filled in [('UCell',-.18,BLUE,'o',True),('Beyondcell',.18,TERRA,'s',True)]:
            r=pairs.loc[(sig,method)]
            interval(ax,r.S_jaccard_min,r.S_jaccard_median,r.S_jaccard_max,i+dy,color,mark,filled)
            if i==0:
                ax.annotate(signed(r.S_jaccard_median),(r.S_jaccard_max,i+dy),xytext=(3,0),
                            textcoords='offset points',va='center',fontsize=6.7,color=color)
    ax.set_xlabel('High-score Jaccard index')
    text(f,92,126,'Points are medians. Lines span the donor range.',7.2,GREY)
    text(f,92,135,'Paclitaxel gene-level agreement',8.3,INK,'bold')
    text(f,92,141.5,f'Spearman ρ = {signed(g.rho_logFC.item())} across {g.n_common_genes.item():,} genes',8.1,TERRA,'bold')
    text(f,92,147.5,'High- vs low-score log fold changes, using Beyondcell.',7.1,GREY)
    text(f,4,46,'Drug / source',7.4,INK,'bold')
    text(f,54.25,46,'Score rank ρ',7.4,INK,'bold','center')
    text(f,77.75,46,'High-score Jaccard',7.15,INK,'bold','center')
    norm=Normalize(0,1)
    for i,r in met.iterrows():
        y=50+i*8.4
        text(f,4,y+4.2,DRUG[r.drug],7.2)
        text(f,25,y+4.2,r.source+('*' if r.primary else ''),6.8,GREY)
        for j,prefix in enumerate(['rho','S_jaccard']):
            median,lo,hi=[r[prefix+'_'+t] for t in ('median','min','max')]
            assert lo<=median<=hi
            cell(f,42.5+j*23.5,y,23.5,8.4,median,norm,
                 [f'{median:.3f}',f'{lo:.2f}–{hi:.2f}'])
    text(f,4,147.5,'* Prespecified primary signature for that drug.',7.1,GREY)
    panel(f,4,162,'C','Matched controls reaching the cutoff')
    panel(f,92,162,'D','Signature scores and measured response')
    text(f,4,168,'Cutoff = 1.3663, the minimum observed NES.',7.15,GREY)
    text(f,92,168,'Six-drug mean for 72-h proliferation inhibition (AUCpi).',7.2,GREY)
    ax=axmm(f,41,175,44,17)
    row_ax(ax,2,(-2,63),[0,20,40,60])
    for i,r in ctrl.iterrows():
        y=175+17*(i+.5)/2
        text(f,4,y,['Expression + detection','Also cell-cycle matched'][i],7.1)
        col = GOLD if i == 0 else DARK_GOLD
        low, mid, high = r.MC95_lower_observed*100, r.observed_exceedance_fraction*100, r.MC95_upper_observed*100
        assert low <= mid <= high
        ax.plot([low, high], [i, i], c=DARK_GOLD, lw=1.12, ls='-' if i == 0 else '--')
        ax.plot(mid, i, ls='', marker='o' if i == 0 else 's', ms=4.1, mew=.85,
                mec=DARK_GOLD, mfc=col if i == 0 else 'white', zorder=4)
        ax.annotate(f'{r.n_observed_at_least_real}/{r.B}',(r.MC95_upper_observed*100,i),xytext=(3,0),
                    textcoords='offset points',va='center',fontsize=6.6)
    ax.set_xlabel('Matched pairs at or above cutoff (%)',fontsize=7.2)
    ax=axmm(f,120,175,56,17)
    row_ax(ax,2,(-.5,.5),[-.5,0,.5])
    zero(ax)
    for i,r in auc.iterrows():
        text(f,92,175+17*(i+.5)/2,METHODS[r.method],7.4)
        u=r.method=='ucell_signed'
        interval(ax,r.ci95_low,r.mean_spearman_rho,r.ci95_high,i,BLUE if u else TERRA,'o' if u else 's',True)
        ax.annotate(signed(r.mean_spearman_rho),(r.mean_spearman_rho,i),xytext=(0,4),
                    textcoords='offset points',ha='center',fontsize=6.7)
    ax.set_xlabel('Mean Spearman ρ',fontsize=7.2)
    text(f,4,206,'Intervals: exact 95% Monte Carlo intervals.',7.1,GREY)
    text(f,92,206,'Intervals: descriptive 95% donor-bootstrap intervals.',7.1,GREY)
    save(f,'Figure_2')


def fig5():
    rates=read('Fig4ABCD_source.csv')
    lines=read('Fig4EF_source.csv')
    est=read('Fig4G_source.csv')
    f=page(225,'Figure 5','Oxaliplatin signature groups and measured drug response',
        'Within-line expression programs in pancreatic organoids and dose–response measurements in the same Krieger lines')
    text(f,4,30.5,'Cells or nuclei below all three program thresholds',9.7,INK,'bold')
    text(f,4,36.8,'Mesenchymal-like, hypoxia and apoptosis programs (159-gene apoptosis set)',7.6,GREY)
    key(f,124,36.6,'High score',GREY,'o')
    key(f,150,36.6,'Low score',GREY,'o',False)
    for letter,px,x,w,y in [('A',4,14,90,50),('C',115,124,51,50),('B',4,14,90,87),('D',115,124,51,87)]:
        sub=rates.loc[rates.panel.eq(letter)].sort_values('plot_donor')
        okay=sub.status.eq('ESTIMABLE_ACTUAL')
        cohort='Krieger' if letter in 'AB' else 'HCMI'
        method=METHODS[sub.method.iloc[0]]
        method_color = BLUE if method == 'UCell' else TERRA
        method_marker = 'o' if method == 'UCell' else 's'
        text(f,px,y-6,letter,10.8,method_color,'bold')
        text(f,px+5.3,y-6,f'{cohort} · {method}   ({okay.sum()}/{len(sub)})',9.2,INK,'bold')
        ax=axmm(f,x,y,w,21)
        ax.set_ylim(-1.3,27)
        ax.set_xlim(-.6,len(sub)-.4)
        donor_labels=[str(r.plot_donor)+('†' if r.plot_flag=='H0' else '') for r in sub.itertuples()]
        ax.set_xticks(range(len(sub)),donor_labels,fontsize=6.3)
        ax.set_yticks([0,10,20],['0','10','20'])
        ax.set_ylabel('%',labelpad=1,rotation=0)
        format_ax(ax)
        for i,r in enumerate(sub.itertuples()):
            if r.status!='ESTIMABLE_ACTUAL':
                assert letter=='A' and r.plot_donor=='p003'
                ax.text(i,10,'NE',ha='center',va='center',fontsize=6.6,color=GREY)
                continue
            high=100*r.S_fraction
            low=100*r.R_fraction
            assert np.isclose(high,100*r.events_S/r.n_S) and np.isclose(low,100*r.events_R/r.n_R)
            ax.plot([i,i],[low,high],c=LIGHT,lw=1.05)
            dot(ax,i,low,method_color,method_marker,False,4.2)
            dot(ax,i,high,method_color,method_marker,True,3.15)
    text(f,4,117,'NE = not estimable (insufficient common support). † One group had zero events. Connected points come from the same donor.',7.3,GREY)
    text(f,4,129,'72-h oxaliplatin response in 11 assay-matched lines',9.7,INK,'bold')
    text(f,4,135.5,'GPX1 excluded from the apoptosis program (158 genes)',7.6,GREY)
    key(f,132,135.5,'UCell',BLUE,'o')
    key(f,150,135.5,'Beyondcell',TERRA,'s')
    for let,x,(endpoint,name) in zip('EF',(4,94),OUTCOMES.items()):
        panel(f,x,144,let,name)
        ax=axmm(f,x+13,150,65,25)
        format_ax(ax)
        ax.set_xlim(-2.5,26)
        ax.set_xticks([0,5,10,15,20,25])
        ax.set_ylim((-.028,.315) if let=='E' else (-.115,.115))
        ax.set_ylabel('AUCpi' if let=='E' else 'AUCd',fontsize=7.5)
        ax.set_yticks([0,.1,.2,.3] if let=='E' else [-.1,-.05,0,.05,.1])
        ax.axhline(0,c=RULE,lw=.6)
        for _,r in lines.iterrows():
            u,b,y=r.ucell_signed_difference_pp,r.bcs_difference_pp,r[endpoint]
            ax.plot([u,b],[y,y],lw=.75,c=LIGHT)
            dot(ax,b,y,TERRA,'s',True,4.4)
            dot(ax,u,y,BLUE,'o',True,2.8)
    text(f,91.5,183,'Difference in fraction below all three thresholds (high score minus low score, percentage points)',7.6,INK,'normal','center')
    panel(f,4,192,'G','Correlations across lines')
    text(f,176,192,'Spearman ρ [95% donor-bootstrap interval]',7.1,GREY,'normal','right')
    ax=axmm(f,58,197,65,17)
    row_ax(ax,4,(-1,1),[-1,-.5,0,.5,1])
    zero(ax)
    i=0
    for endpoint,name in OUTCOMES.items():
        for method,algorithm in METHODS.items():
            r=est.loc[est.method.eq(method)&est.endpoint.eq(endpoint)].iloc[0]
            assert r.bootstrap_95_lower<0<r.bootstrap_95_upper and r.n_donors==11
            assert np.isclose(r.rho,lines[method+'_difference_pp'].rank().corr(lines[endpoint].rank()))
            u=method=='ucell_signed'
            interval(ax,r.bootstrap_95_lower,r.rho,r.bootstrap_95_upper,i,BLUE if u else TERRA,'o' if u else 's',True)
            yy=197+(i+.5)*17/4
            text(f,4,yy,'AUCpi' if endpoint=='proliferation_inhibition_AUC' else 'AUCd',7.1)
            text(f,20,yy,algorithm,7.1)
            text(f,131,yy,f'{signed(r.rho)}   [{signed(r.bootstrap_95_lower)}, {signed(r.bootstrap_95_upper)}]',7.2)
            i+=1
    save(f,'Figure_5')


if __name__ == '__main__':
    fig2()
    fig5()
