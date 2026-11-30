# Based on the verified six-cohort and held-out-donor plotting functions.
# Run this script alongside methods_response.py to reproduce main Figures 2–5.
from pathlib import Path
import hashlib
import importlib.util
import sys
sys.dont_write_bytecode = True

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

PACKAGE = Path(__file__).resolve().parents[2]
MAN = PACKAGE.parent
MAIN = PACKAGE/'Main figures'
MAIN.mkdir(exist_ok=True)
SRC = MAN/'author_proof_four_figures_20261124/work/figures'

def module(path):
    spec=importlib.util.spec_from_file_location(path.stem,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
blue, terra, jade, gold, dark_gold = '#4A7BB3','#C3634A','#369479','#DEBC63','#92743E'
plum, ink, grey = '#682C5F','#20191D','#554F4C'
plt.rcParams.update({'font.family':'Arial','axes.grid':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.right':False,'axes.spines.top':False,'axes.labelcolor':ink,'text.color':ink,'font.size':8,'axes.titlesize':9,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'axes.edgecolor':'#93897F','axes.linewidth':.6,'xtick.color':grey,'ytick.color':grey,'xtick.major.size':2.4,'ytick.major.size':2.4})
def finish(fig, dest, title):
    fig.canvas.draw()
    for label in fig.texts:
        bbox = label.get_window_extent(fig.canvas.get_renderer())
        assert bbox.x0 >= 0 and bbox.x1 <= fig.bbox.width and bbox.y0 >= 0 and bbox.y1 <= fig.bbox.height, label.get_text()
    fig.savefig(dest.with_suffix('.pdf'),metadata={'Title':title},facecolor='white')
    fig.savefig(dest.with_suffix('.png'),dpi=300,facecolor='white')
    plt.close(fig)
def header(fig, label, title, sub):
    fig.text(.025,.985,label,va='top',fontsize=8.5,color=blue,weight='bold')
    fig.text(.025,.947,title,va='top',fontsize=13,weight='bold')
    fig.text(.025,.901,sub,va='top',fontsize=8,color=grey)
def panel(ax,letter,word):
    ax.set_title(letter+'   '+word,loc='left',fontsize=9.1,fontweight='bold',color=ink,pad=9)
def rowaxis(ax,zero=True):
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0)
    if zero: ax.axvline(0,color='#93897F',lw=.65,ls=(0,(2.5,2.5)),zorder=0)
def fig3():
    source=module(SRC/'build_state_fig2.py')
    A,B,C=[pd.read_csv(SRC/f'Fig2{x}_source.csv') for x in 'ABC']
    for x in 'ABC': assert hashlib.sha256((SRC/f'Fig2{x}_source.csv').read_bytes()).hexdigest()==source.HASHES[x]
    A=A[A.plotted=='yes']; B=B[B.plotted=='yes']
    assert len(A)==35 and (A.effect164>0).sum()==34 and sum(A.S)==21912 and sum(A.R)==21940
    fig=plt.figure(figsize=(7.20,7.55));header(fig,'Figure 3','Irinotecan signature groups and cell-cycle expression','Concordant high and low groups defined by UCell and Beyondcell')
    fig.text(.026,.842,'A   Cell-cycle expression across six studies',size=10,weight='bold')
    ax=fig.add_axes([.32,.652,.55,.15]); rowaxis(ax)
    studies=['Krieger pancreatic PDOs','GSE173278 GBM explants','GSE297148 HCMI pancreatic PDOs','GSE185214 GBM organoids','GSE214295 pancreatobiliary PDOs','GSE294559 colorectal tumor PDOs']
    for j,((k,_),nm) in enumerate(zip(source.STUDIES,studies)):
        g=A[A.dataset_id==k];xx=g.effect164.tolist()
        for x,dy in zip(xx,source.donor_offsets(xx)):
            ax.scatter(x,j+dy,s=17,color=plum if x<0 else jade,marker='s' if x<0 else 'o',linewidths=.35,edgecolors='white',zorder=3)
            if x<0:ax.annotate('P005',(x,j+dy),xytext=(4,5),textcoords='offset points',fontsize=6.4,color=plum)
        ax.text(1.06,j,f'{sum(x>0 for x in xx)}/{len(xx)}',transform=ax.get_yaxis_transform(),va='center',fontsize=8)
    ax.set(yticks=range(6),yticklabels=studies,ylim=(5.6,-.65),xlim=(-.035,.235),xlabel='High minus low, mean log1p(CP10k)')
    fig.text(.895,.812,'Positive / evaluable',size=6.6,ha='center',color=grey)
    fig.text(.026,.558,'B   Cell-cycle expression under matched control signatures',size=10,weight='bold')
    ax=fig.add_axes([.32,.435,.55,.085]);rowaxis(ax)
    rng=np.random.default_rng(20261123)
    for j,(study,n) in enumerate([('Krieger2021_PDAC',191),('GSE294559',170)]):
        group=B[B.dataset_id==study];ctrl=group[group.kind=='control'].plotted_value;real=group[group.kind=='real'].plotted_value.item();assert len(ctrl)==n and sum(ctrl>=real)==0
        ax.scatter(ctrl,rng.uniform(-.21,.21,len(ctrl))+j,s=8,alpha=.73,facecolors=gold,edgecolors=dark_gold,lw=.24)
        ax.scatter(real,j,s=27,color=jade,marker='D');ax.annotate(f'{real:+.3f}',(real,j),xytext=(-1,7),textcoords='offset points',ha='center',fontsize=7,color='#286653')
        ax.text(1.06,j,f'0/{n}',transform=ax.get_yaxis_transform(),va='center',fontsize=8)
    ax.set(ylim=(1.6,-.8),xlim=(-.115,.21),yticks=[0,1],yticklabels=['Krieger (12 donors)','Colorectal tumor PDOs (9 donors)'],xlabel='Donor mean contrast, mean log1p(CP10k)')
    fig.text(.905,.522,'At or above / tested',size=6.6,ha='center',color=grey)
    fig.text(.32,.36,'Circles, matched controls     Diamonds, observed irinotecan signature',size=7.3,color=grey)
    fig.text(.026,.31,'C   Cell-cycle RNA and E2F motif accessibility in the same nuclei',size=10,weight='bold')
    for j,(key,name,unit) in enumerate([('same_RNA_M2','Cell-cycle expression','Mean log1p(CP10k)'),('same_ATAC_Z_M2','E2F1 motif accessibility (MA0024.3)','chromVAR Z score')]):
        ax=fig.add_axes([.11+j*.51,.085,.335,.16]);rowaxis(ax)
        for i,r in C.iterrows():
            x=r[key]; ax.scatter(x,i,s=16,color=plum if x<0 else jade,marker='s' if x<0 else 'o')
        ax.set(yticks=range(len(C)),yticklabels=C.donor,ylim=(8.7,-.7),xlabel=unit)
        ax.set_title(name,loc='left',size=8.3,pad=5)
    assert len(C)==9 and sum((C.same_RNA_M2>0)&(C.same_ATAC_Z_M2>0))==7
    fig.text(.025,.015,'One point per donor in each panel C plot. Squares mark negative contrasts.',size=7.5,color=grey)
    finish(fig,MAIN/'Figure_3','Irinotecan signature groups and cell-cycle expression')
def fig4():
    source=module(SRC/'build_promoted_fig3.py'); rows,stats=source.load_results()
    t=pd.DataFrame(rows);fig=plt.figure(figsize=(7.2,6.45))
    header(fig,'Figure 4','Held-out irinotecan response in the Utrecht cohort','18 donors, 19 colorectal tumor organoid lines and 60 measurements of 6-day relative viability AUC')
    xpos=[.097,.45,.755]; widths=[.28,.213,.215]
    for j,(x,w,title) in enumerate(zip(xpos,widths,['Absolute error','Change in error','Donor deletion'])):
        ax=fig.add_axes([x,.235,w,.49]);rowaxis(ax,j>0)
        panel(ax,'ABC'[j],title);ax.set_ylim(17.7,-.7)
        if j==0:
            for i,r in t.iterrows():
                a,b=map(float,[r.mae_cycle,r.mae_cycle_signature]);ax.plot([a,b],[i,i],lw=.8,c='#BEB3AD')
                ax.scatter(a,i,s=17,fc='white',ec=grey,zorder=3);ax.scatter(b,i,s=13,c=jade,marker='s',zorder=4)
            ax.set(yticks=range(18),yticklabels=[r.donor+('*' if r.n_lines=='2' else '') for r in t.itertuples()],xlabel='Absolute error (AUC)')
        else:
            key='delta' if j==1 else 'delta_after_revalidation'
            ax.scatter(t[key].astype(float),range(18),s=16,color=plum,marker='o' if j==1 else 'D')
            ax.set(yticks=[],xlabel='Δ error (AUC)' if j==1 else '17-donor Δ MAE (AUC)')
            if j==2:ax.axvline(stats['delta'],color=ink,ls=':',lw=1.2)
            if j==2:ax.set_xticks([-.012,-.006,0],['−0.012','−0.006','0'])
    fig.text(.097,.796,'○  Cell cycle only',color=grey,size=8)
    fig.text(.34,.796,'■  Cell cycle + signature',color='#286653',size=8)
    fig.text(.097,.144,'Donor-weighted MAE',size=8,color=grey)
    fig.text(.097,.101,f"{stats['mae_cycle']:.3f}",size=14,color=grey,weight='bold');fig.text(.24,.101,f"{stats['mae_cycle_signature']:.3f}",size=14,color='#286653',weight='bold')
    fig.text(.45,.144,'Cycle only minus cycle + signature',size=8,color=grey)
    fig.text(.45,.101,('Δ = '+f"{stats['delta']:.3f}".replace('-','−')),size=14,weight='bold',color=plum)
    fig.text(.097,.039,'* P19a and P19b were held out together. The dotted line in C marks the full-cohort difference.',size=7.5,color=grey)
    finish(fig,MAIN/'Figure_4','Utrecht donor-held-out prediction errors')


if __name__ == '__main__':
    fig3()
    fig4()
