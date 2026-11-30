# Academic Figure Skill Asset Confirmation (verified against assets/figures/)
# (A) Annotated heatmap, parameter inheritance from heatmap/plot_comparison.py.
# (B) Empirical control exceedance curve, exact step construction from the approved figure.
# Re-run using the project Python runtime, retaining the current release data tree.
from pathlib import Path
import json
import hashlib


import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd

WORK = Path(__file__).resolve().parent
OUT = WORK.parents[1]/'Proposed figures'
ROOT = WORK.parents[3]
OUT.mkdir(exist_ok=True)
OLD = ROOT/'manuscript/four_figure_preview_20261130'
receipt = json.loads((OLD/'数值核对.json').read_text(encoding='utf-8'))
SRC = receipt['source_files_relative_to_repair']
METHODS = {'ucell_signed':'UCell', 'bcs':'Beyondcell'}
INK, GREY, AXIS = '#20191D','#554F4C','#93897F'
MINERAL, TERRACOTTA = '#4A7BB3','#C3634A'
METHOD_COLOR = {'ucell_signed': MINERAL, 'bcs': TERRACOTTA}
JADE, WHEAT, GOLD = '#369479','#DEBC63','#92743E'
PLUM = LinearSegmentedColormap.from_list('plum_NES',['#F8D8F0','#E09CCF','#682C5F'])
W = 183
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','Liberation Sans'],
  'font.size':8,'axes.labelsize':8,'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7,
  'legend.fontsize':8,'figure.titlesize':9,'axes.spines.top':False,'axes.spines.right':False,
  'axes.linewidth':.6,'xtick.direction':'out','ytick.direction':'out','xtick.major.width':.6,
  'ytick.major.width':.6,'legend.frameon':False,'text.color':INK,'axes.labelcolor':INK,
  'axes.edgecolor':AXIS,'xtick.color':GREY,'ytick.color':GREY,'pdf.fonttype':42,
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
    text(f,4,5,id,8.3,MINERAL,'bold')
    text(f,4,12.6,title,13,INK,'bold')
    text(f,4,19.5,context,8,GREY)
    return f


def text(f,x,y,s,size=8,color=INK,weight='normal',align='left'):
    return f.text(x/W,1-y/f.height,s,fontsize=size,color=color,weight=weight,
                  ha=align,va='center',linespacing=1.13)


def panel(f,x,y,letter,title):
    text(f,x,y,letter,10.8,MINERAL,'bold')
    text(f,x+5.3,y,title,9.2,INK,'bold')


def axmm(f,x,y,w,h):
    return f.add_axes([x/W,1-(y+h)/f.height,w/W,h/f.height])


def format_ax(ax):
    ax.tick_params(length=2.5,pad=2.5)
    ax.set_axisbelow(True)


def cell(f,x,y,w,h,value,norm,lines,min_cell=False):
    col=PLUM(norm(value))
    f.add_artist(Rectangle((x/W,1-(y+h)/f.height),w/W,h/f.height,transform=f.transFigure,
                           facecolor=col,edgecolor='white',linewidth=.6))
    def luminance(rgb):
        components = np.asarray(rgb[:3])
        linear = np.where(components <= .04045, components/12.92, ((components+.055)/1.055)**2.4)
        return np.dot(linear, [.2126,.7152,.0722])

    background = luminance(col)
    dark = luminance(mpl.colors.to_rgb(INK))
    fg = 'white' if 1.05/(background+.05) >= (background+.05)/(dark+.05) else INK
    if len(lines)==1:
        text(f,x+w/2,y+h/2,lines[0],8.8,fg,'bold' if min_cell else 'normal','center')
    else:
        text(f,x+w/2,y+h*.33,lines[0],7.8,fg,'bold','center')
        text(f,x+w/2,y+h*.76,lines[1],5.9,fg,'normal','center')
    if min_cell:
        f.add_artist(Rectangle(((x+.27)/W,1-(y+h-.27)/f.height),(w-.54)/W,(h-.54)/f.height,
                               transform=f.transFigure,fill=False,edgecolor=JADE,linewidth=1.25))


def save(f,name):
    # Use the print canvas as the bounding box so the heatmap and control curves retain their print dimensions.
    f.canvas.draw()
    renderer=f.canvas.get_renderer()
    for t in f.texts:
        b=t.get_window_extent(renderer)
        assert b.x0>=0 and b.x1<=f.bbox.width and b.y0>=0 and b.y1<=f.bbox.height, t.get_text()
    for ext in ('pdf','png'):
        f.savefig(OUT/(name+'.'+ext),dpi=300,metadata={'Title':name} if ext=='pdf' else None)
    plt.close(f)


def draw_paclitaxel():
    results=read('all_primary_target_pathways.csv')
    minima=read('paired_reference_endpoints.csv')
    obs=results.loc[results.pair_id.eq('real')]
    keys=['study','method','mode','pathway']
    assert len(obs)==16 and not obs.duplicated(keys).any()
    observed=obs.set_index(keys).NES
    threshold=observed.min()
    actual=results.groupby('pair_id').NES.agg(['min','count'])
    assert actual['count'].eq(16).all() and len(actual)==399
    assert np.allclose(actual['min'],minima.set_index('pair_id').T_min_NES.reindex(actual.index))
    assert np.isclose(minima.loc[minima.family.eq('real'),'T_min_NES'].item(),threshold)
    f=page(174,'Proposed supplementary figure','High-scoring cells show cell-cycle enrichment with either paclitaxel signature',
        'High- versus low-score cells in 12 pancreatic organoid lines   ·   16 prespecified combinations')
    panel(f,4,31,'A','Normalized enrichment scores for the observed signatures')
    text(f,4,47,'Source',7.6,INK,'bold')
    text(f,25,47,'Method',7.6,INK,'bold')
    for j,heading in enumerate(['All ranked genes','Signature input genes excluded']):
        cx=78+64*j
        text(f,cx,39,heading,8.3,INK,'bold','center')
        for k,s in enumerate(['E2F targets','G2M checkpoint']):
            text(f,62+64*j+32*k,47,s,7.4,GREY,'normal','center')
    norm=Normalize(1.25,4.0)
    for i,(study,method) in enumerate((s,m) for s in ['CTRP','PRISM'] for m in METHODS):
        y=51+i*7.8+(1.3 if i>=2 else 0)
        if i%2==0:text(f,4,y+3.9,study,8.2,INK,'bold')
        text(f,25,y+3.9,METHODS[method],7.8, METHOD_COLOR[method])
        for j,(mode,tag) in enumerate((m,p) for m in ['full','remove_input_union'] for p in
                                     ['HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT']):
            v=observed.loc[study,method,mode,tag]
            cell(f,46+j*32,y,32,7.8,v,norm,[f'{v:.3f}'],np.isclose(v,threshold))
    text(f,4,90,'The outlined cell is the smallest observed NES and defines the reference cutoff below.',7.7,GREY)
    panel(f,4,102,'B','How often do matched gene-set pairs reach the observed minimum?')
    ax=axmm(f,18,112,95,43)
    xmin,xmax=-4.15,3
    ax.set(xlim=(xmin,xmax),ylim=(-2,103),xlabel='Minimum NES across the 16 combinations',
           ylabel='Pairs at or above cutoff (%)')
    ax.set_xticks(range(-4,4))
    ax.set_yticks([0,25,50,75,100])
    format_ax(ax)
    ax.axvline(threshold,c=JADE,ls=(0,(2.4,2.1)),lw=1)
    ax.text(threshold,104,f'{threshold:.4f}',ha='center',va='bottom',fontsize=7.0,color=JADE)
    totals=[]
    for i,(family,color,marker,ls) in enumerate([('expression_matched',WHEAT,'o','-'),
                                                  ('cycle_matched',GOLD,'s',(0,(4,2)))]):
        vals=np.sort(minima.loc[minima.family.eq(family),'T_min_NES'].to_numpy())
        assert len(vals)==199 and np.isfinite(vals).all()
        xx=np.r_[xmin,np.unique(vals),xmax]
        pct=100*(len(vals)-np.searchsorted(vals,xx,side='left'))/len(vals)
        if i == 0:
            ax.step(xx,pct,where='pre',color=GOLD,lw=1.85,ls=ls)
        ax.step(xx,pct,where='pre',color=color,lw=1.35,ls=ls)
        count=int(np.count_nonzero(vals>=threshold))
        fraction=100*count/len(vals)
        ax.plot(threshold,fraction,ls='none',marker=marker,ms=4.5,
                mec=GOLD,mfc=color if i==0 else 'white',mew=.9,zorder=4)
        yy=120+i*22
        text(f,124,yy,['Expression and detection','Also matched on correlation'][i],7.7,INK,'bold')
        text(f,124,yy+4.5,['matched','with cell-cycle expression'][i],7.7,INK,'bold')
        text(f,124,yy+10.7,f'{count}/199  ({fraction:.1f}%)',9,INK,'bold')
        if i == 0:
            f.add_artist(Line2D([116/W,122/W],[1-yy/f.height]*2,transform=f.transFigure,lw=1.85,c=GOLD))
        f.add_artist(Line2D([116/W,122/W],[1-yy/f.height]*2,transform=f.transFigure,lw=1.5,c=color,ls=ls))
        totals.append(count)
    assert totals==[4,78]
    text(f,4,169,'Each curve uses all 199 control pairs in its matching scheme. Markers give the fraction at the unrounded observed cutoff.',7.25,GREY)
    save(f,'Paclitaxel_enrichment')



if __name__ == "__main__":
    draw_paclitaxel()
