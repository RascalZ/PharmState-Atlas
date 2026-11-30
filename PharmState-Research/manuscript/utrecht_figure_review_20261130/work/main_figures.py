from pathlib import Path
import sys, os, csv, re, json, hashlib, subprocess, importlib.util
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import Bbox

WORK = Path(__file__).resolve().parent
OUT = WORK.parent
MAN = OUT.parent
PROOF = MAN/'utrecht_results_20261130'
EXP = MAN.parent/'exploration'
BASE = MAN/'round2_spacing_20261127'
SRC = MAN/'author_proof_four_figures_20261124/work/figures'
DB = PROOF/'数据库图与补充材料'
MAIN, SUP, CAND = (OUT/k for k in ('Main figures','Supplementary figures','Proposed figures'))
for d in [MAIN,SUP,CAND]: d.mkdir(exist_ok=True)
sys.path.extend([str(WORK/'lib'),str(WORK/'svglib')])
import pymupdf as pdf
def module(path):
    spec=importlib.util.spec_from_file_location(path.stem,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
frozen=module(MAN/'four_figures_english_20261130/render_figures.py')
blue,red,ink,grey,purple='#2166AC','#A54929','#182D39','#50636E','#704079'
plt.rcParams.update({'font.family':'Arial','axes.grid':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.right':False,'axes.spines.top':False,'axes.labelcolor':ink,'text.color':ink,'font.size':8,'axes.titlesize':9,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'xtick.major.size':2.4,'ytick.major.size':2.4})
def finish(fig, dest, title):
    fig.savefig(dest.with_suffix('.pdf'),metadata={'Title':title},facecolor='white')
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
    if zero: ax.axvline(0,color='#85939b',lw=.65,ls=(0,(2.5,2.5)),zorder=0)
def fig1():
    # Retain the approved scientific icons and the original result geometry.
    svg=ET.parse(BASE/'图源/Fig1.svg')
    ns='{http://www.w3.org/2000/svg}'
    ET.register_namespace('',ns[1:-1])
    repl={'Within-culture cell states':'Cell states within cultures','Paired tumor / adjacent normal cultures':'Paired tumor and adjacent normal cultures','sc/snRNA':'sc/snRNA-seq','RNA+ATAC':'RNA + ATAC','donor contrasts · 6 studies':'within-study donor contrasts','Higher cell-cycle RNA in high-score cells':'Higher cell-cycle gene expression','RNA and E2F-like accessibility ↑ in 7/9 CRC donors':'Both RNA and E2F motif accessibility higher in 7/9 donors','Pilot cohort reused · 11 donors':'Pilot cohort, 11 matched lines','More high-score cells were triple-low':'More high-score cells below all 3 cutoffs','Krieger and HCMI cultures':'Krieger and HCMI pancreatic cultures','Held-out MAE for 6-day viability AUC':'Held-out error for 6-day viability AUC','UCell / Beyondcell':'UCell and Beyondcell'}
    for t in svg.findall('.//'+ns+'text'):
        key=t.text or ''
        t.text=repl.get(key,key)
        if key in ('sc/snRNA','RNA+ATAC','Microarray'):
            t.set('font-size','12.7')
        if key in ('RNA and E2F-like accessibility ↑ in 7/9 CRC donors','More high-score cells were triple-low','Paired tumor / adjacent normal cultures'):
            t.set('font-size',{'R':'12.7','M':'16.1','P':'13.6'}[key[0]])
    paper=svg.find('.//'+ns+'g[@id="paper"]')
    for t in list(paper):
        if t.tag==ns+'rect' and t.get('width')=='4.4' or t.tag==ns+'path':paper.remove(t)
        elif t.tag==ns+'rect' and t.get('rx')=='13':t.set('rx','4')
    root=svg.getroot()
    root.set('height','109.54mm');root.set('viewBox','0 0 1170 712')
    title_group=ET.SubElement(root,ns+'g',{'id':'figure-title'})
    for y,phrase,sz,color in [('31','Figure 1','19','#2166AC'),('76','Within-culture cell states and measured drug response','30','#182D39')]:
        ET.SubElement(title_group,ns+'text',{'x':'32','y':y,'font-size':sz,'font-weight':'700','fill':color}).text=phrase
    svg.write(WORK/'Figure_1.svg',encoding='utf-8',xml_declaration=True)
    # Chromium uses the same installed Arial font for the editable SVG and its vector PDF.
    import shutil
    dlls=os.add_dll_directory('C:/poppler/Library/bin')
    os.environ['PATH']='C:/poppler/Library/bin;'+os.environ['PATH']
    import cairosvg
    cairosvg.svg2pdf(url=str(WORK/'Figure_1.svg'),write_to=str(MAIN/'Figure_1.pdf'))
    assert (MAIN/'Figure_1.pdf').stat().st_size>10000
    shutil.copy2(WORK/'Figure_1.svg',MAIN/'Figure_1.svg')
def frozen_plots():
    frozen.rule=lambda *args:None
    original=frozen.text
    def write(fig,x,y,s,*args,**kwargs):
        s=s.replace(' (Fig. S16)','').replace('Supplementary Figure S16','Proposed supplementary figure').replace('  |  ','   ·   ')
        return original(fig,x,y,s,*args,**kwargs)
    frozen.text=write
    def save(fig,name):
        dest={'Figure_2':MAIN/'Figure_2','Figure_5':MAIN/'Figure_5','Figure_S16':CAND/'Paclitaxel_enrichment'}[name]
        if name=='Figure_2':
            # The proof cites A for a fixed signature and B for a fixed method.
            # Move whole panels, including their independent coordinate systems.
            shift=88/frozen.W
            for label in fig.texts:
                x,y=label.get_position()
                if 27 <= (1-y)*fig.height <= 150:
                    label.set_position((x+shift if x<90/frozen.W else x-shift,y))
                    if label.get_text() in ('A','B'):
                        label.set_text({'A':'B','B':'A'}[label.get_text()])
            from matplotlib.patches import Rectangle
            for a in fig.artists:
                if isinstance(a,Rectangle):
                    a.set_x(a.get_x()-shift)
                elif isinstance(a,Line2D):
                    a.set_xdata(np.asarray(a.get_xdata())+shift)
            ax=fig.axes[0];x,y,width,height=ax.get_position().bounds
            ax.set_position([x+shift,y,width,height])
        fig.canvas.draw()
        finish(fig,dest,name)
    frozen.save=save
    frozen.fig2();frozen.fig5();frozen.s16()
    r=(MAN/'four_figures_english_20261130/render_paired.R').read_text('utf-8')
    r=re.sub(r'^\s*line_mm\(4,179,\d+\)\s*$', '',r,flags=re.M)
    r=r.replace('"Supplementary Figure S17"','"Proposed supplementary figure"').replace('Figure_S17.','Irinotecan_paired.')
    script=WORK/'paired.R';script.write_text(r,encoding='utf8')
    pair=next((EXP/'r3_irinotecan_crc_multiome_20261120/figures').glob('*tumour_normal_irinotecan_source.csv'))
    import shutil
    shutil.copyfile(pair,WORK/'paired_source.csv')
    subprocess.run(['D:/Env/R-4.4.0/bin/Rscript.exe','../work/paired.R','../work/paired_source.csv'],cwd=CAND,check=True)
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
            ax.scatter(x,j+dy,s=17,color=red if x<0 else blue,marker='s' if x<0 else 'o',linewidths=.35,edgecolors='white',zorder=3)
            if x<0:ax.annotate('P005',(x,j+dy),xytext=(4,5),textcoords='offset points',fontsize=6.4,color=red)
        ax.text(1.06,j,f'{sum(x>0 for x in xx)}/{len(xx)}',transform=ax.get_yaxis_transform(),va='center',fontsize=8)
    ax.set(yticks=range(6),yticklabels=studies,ylim=(5.6,-.65),xlim=(-.035,.235),xlabel='High minus low, mean log1p(CP10k)')
    fig.text(.895,.812,'Positive / evaluable',size=6.6,ha='center',color=grey)
    fig.text(.026,.558,'B   Cell-cycle expression under matched control signatures',size=10,weight='bold')
    ax=fig.add_axes([.32,.435,.55,.085]);rowaxis(ax)
    rng=np.random.default_rng(20261123)
    for j,(study,n) in enumerate([('Krieger2021_PDAC',191),('GSE294559',170)]):
        group=B[B.dataset_id==study];ctrl=group[group.kind=='control'].plotted_value;real=group[group.kind=='real'].plotted_value.item();assert len(ctrl)==n and sum(ctrl>=real)==0
        ax.scatter(ctrl,rng.uniform(-.21,.21,len(ctrl))+j,s=8,alpha=.40,color=grey,lw=0)
        ax.scatter(real,j,s=27,color=blue,marker='D');ax.annotate(f'{real:+.3f}',(real,j),xytext=(-1,7),textcoords='offset points',ha='center',fontsize=7,color=blue)
        ax.text(1.06,j,f'0/{n}',transform=ax.get_yaxis_transform(),va='center',fontsize=8)
    ax.set(ylim=(1.6,-.8),xlim=(-.115,.21),yticks=[0,1],yticklabels=['Krieger (12 donors)','Colorectal tumor PDOs (9 donors)'],xlabel='Donor mean contrast, mean log1p(CP10k)')
    fig.text(.905,.522,'At or above / tested',size=6.6,ha='center',color=grey)
    fig.text(.32,.36,'Gray points, matched controls     Blue diamonds, irinotecan signature',size=7.3,color=grey)
    fig.text(.026,.31,'C   Cell-cycle RNA and E2F motif accessibility in the same nuclei',size=10,weight='bold')
    for j,(key,name,unit) in enumerate([('same_RNA_M2','Cell-cycle expression','Mean log1p(CP10k)'),('same_ATAC_Z_M2','E2F1 motif accessibility (MA0024.3)','chromVAR Z score')]):
        ax=fig.add_axes([.11+j*.51,.085,.335,.16]);rowaxis(ax)
        for i,r in C.iterrows():
            x=r[key]; ax.scatter(x,i,s=16,color=red if x<0 else blue,marker='s' if x<0 else 'o')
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
                a,b=map(float,[r.mae_cycle,r.mae_cycle_signature]);ax.plot([a,b],[i,i],lw=.8,c='#adb9bd')
                ax.scatter(a,i,s=17,fc='white',ec=blue,zorder=3);ax.scatter(b,i,s=13,c=red,marker='s',zorder=4)
            ax.set(yticks=range(18),yticklabels=[r.donor+('*' if r.n_lines=='2' else '') for r in t.itertuples()],xlabel='Absolute error (AUC)')
        else:
            key='delta' if j==1 else 'delta_after_revalidation'
            ax.scatter(t[key].astype(float),range(18),s=16,color=blue if j==1 else red,marker='o' if j==1 else 'D')
            ax.set(yticks=[],xlabel='Δ error (AUC)' if j==1 else '17-donor Δ MAE (AUC)')
            if j==2:ax.axvline(stats['delta'],color=ink,ls=':',lw=1.2)
            if j==2:ax.set_xticks([-.012,-.006,0],['−0.012','−0.006','0'])
    fig.text(.097,.796,'○  Cell cycle only',color=blue,size=8)
    fig.text(.34,.796,'■  Cell cycle + signature',color=red,size=8)
    fig.text(.097,.144,'Donor-weighted MAE',size=8,color=grey)
    fig.text(.097,.101,'0.104',size=14,color=blue,weight='bold');fig.text(.24,.101,'0.113',size=14,color=red,weight='bold')
    fig.text(.45,.144,'Cycle only minus cycle + signature',size=8,color=grey)
    fig.text(.45,.101,'Δ = −0.008',size=14,weight='bold')
    fig.text(.097,.039,'* P19a and P19b were held out together. The dotted line in C marks the full-cohort difference.',size=7.5,color=grey)
    finish(fig,MAIN/'Figure_4','Utrecht donor-held-out prediction errors')
def fig6():
    module(WORK/'atlas_current/render.py').render(MAIN/'Figure_6.pdf')
def s8():
    table=pd.read_csv(next((BASE/'补充表').glob('S3*.csv')))
    t=table[table['Program version']=='fixed_full']
    cols=['Observed High − Low (fraction)','Linear High − Low (fraction)','Standardized High − Low (fraction)']
    status=t['Fit status'].value_counts()
    assert len(t)==32 and list(status.loc[['ESTIMABLE','HOLD_PRIOR_ZERO_EVENT','HOLD_PRIOR_SUPPORT']])==[27,4,1]
    assert t[cols].notna().sum().tolist()==[31,27,27]
    assert np.allclose(t[cols[0]].dropna(),(t['High events']/t['High n']-t['Low events']/t['Low n']).dropna())
    both=t[t['Fit status']=='ESTIMABLE']
    assert (np.sign(both[cols[1]])==np.sign(both[cols[2]])).all()
    fig=plt.figure(figsize=(7.2,7.05))
    header(fig,'Supplementary Figure S8','Observed and model-based triple-low contrasts','Oxaliplatin signature groups, full program sets and the same cells or nuclei within each comparison')
    keys=[('Observed',grey,'o'),('Linear model (M2)',blue,'^'),('Standardized logistic model',red,'s')]
    fig.legend([Line2D([],[],ls='',marker=m,color=c,ms=4) for _,c,m in keys],[k for k,_,_ in keys],
               frameon=False,loc='upper left',bbox_to_anchor=(.016,.865),ncol=3,fontsize=7.6)
    for j,(method,title) in enumerate([('ucell_signed','UCell'),('bcs','Beyondcell')]):
        fig.text(.14+j*.495,.767,title,weight='bold',size=10)
        for k,(study,y,h,cohort) in enumerate([('Krieger2021_PDAC',.368,.335,'Krieger pancreatic PDOs, cells'),('GSE297148',.14,.12,'HCMI pancreatic PDOs, nuclei')]):
            ax=fig.add_axes([.14+j*.495,y,.32,h]);rowaxis(ax)
            frame=t[(t.Study==study)&(t.Method==method)].sort_values('Donor')
            donors=[s.split('::')[-1].replace('HCM-','').replace('-C25','') for s in frame.Donor]
            if j==0:fig.text(.025,y+h+.023,cohort,size=8,weight='bold',color=grey)
            for r,(_,row) in enumerate(frame.iterrows()):
                for shift,col,(_,color,mark) in zip([-.19,0,.19],cols,keys):
                    if pd.notna(row[col]):ax.scatter(100*row[col],r+shift,s=14,marker=mark,c=color,lw=0)
                if row['Fit status']!='ESTIMABLE':
                    ax.text(-3.7,r,'HS' if row['Fit status']=='HOLD_PRIOR_SUPPORT' else 'H0',ha='center',va='center',size=6.4,color=red)
            ax.set(yticks=range(len(frame)),yticklabels=donors,ylim=(len(frame)-.45,-.55),xlim=(-6,32),xticks=[0,10,20,30])
            if k==1:ax.set_xlabel('High minus low (percentage points)')
    fig.text(.025,.031,'H0, zero events in one group. HS, insufficient common support. Both models were estimable at 27 of 32 positions.',size=7.3,color=grey)
    finish(fig,SUP/'Figure_S8','Observed and model-based triple-low contrasts')
def s16():
    case=EXP/'pharmstate_tools_20261130/case';ds=pd.read_csv(DB/'图S16_逐点来源.csv');st=pd.read_csv(case/'study_effects.csv');auc=pd.read_csv(case/'auc_summary.csv').iloc[0]
    fig=plt.figure(figsize=(7.2,6.05));header(fig,'Supplementary Figure S16','DNA repair expression and measured irinotecan response','Concordant high versus low irinotecan signature groups in pancreatic and colorectal tumor organoids')
    for j,(study,label,n,registered) in enumerate([('krieger','Pancreatic PDOs',5,12),('gse294559','Colorectal PDOs',7,9)]):
        table=ds[(ds.study==study)&(ds.geneset=='primary')].pivot(index='donor',columns='model',values='effect').dropna()
        assert len(table)==n
        ax=fig.add_axes([.10+.5*j,.515,.355,.225]);rowaxis(ax)
        panel(ax,'AB'[j],f'{label} ({n}/{registered} donors)')
        for k,r in enumerate(table.itertuples()):
            ax.plot([r.depth,r.depth_cycle],[k,k],c='#A8B6BF',lw=1)
            ax.scatter(r.depth,k,facecolor='white',edgecolor=blue,s=23,zorder=3);ax.scatter(r.depth_cycle,k,c=red,s=19,marker='D',zorder=3)
        ax.set(yticks=range(n),yticklabels=table.index,ylim=(n-.45,-.55),xlim=(-.011,.024),xlabel='High minus low, mean log1p(CP10k)')
        ax.set_xticks([-.01,0,.01,.02],['−0.01','0','0.01','0.02'])
    fig.legend(handles=[Line2D([],[],ls='',marker='o',mfc='white',mec=blue,label='RNA depth adjusted'),Line2D([],[],ls='',marker='D',color=red,label='RNA depth and cell cycle adjusted')],loc='center left',bbox_to_anchor=(.022,.813),ncol=2,frameon=False,fontsize=7.9)
    ax=fig.add_axes([.14,.135,.31,.21]);panel(ax,'C','Donor-weighted mean');rowaxis(ax)
    for j,k in enumerate(['krieger','gse294559']):
        for off,m,col,mk in [(-.13,'depth',blue,'o'),(.13,'depth_cycle',red,'D')]:
            r=st.query("study==@k and geneset=='primary' and model==@m").iloc[0];ax.plot([r.ci_low,r.ci_high],[j+off]*2,c=col,lw=1.1);ax.scatter(r['mean'],j+off,s=18,marker=mk,facecolors='white' if mk=='o' else col,edgecolors=col,zorder=3)
    ax.set(yticks=[0,1],yticklabels=['Pancreatic','Colorectal'],ylim=(1.55,-.55),xlabel='Mean contrast and 95% interval')
    ax=fig.add_axes([.63,.135,.32,.21]);panel(ax,'D','Matched 72-hour assay');ax.axvline(0,c=grey,lw=.65,ls=':')
    pairs=pd.read_csv(DB/'D_culture_pairs.csv');assert len(pairs)==auc.n_pairs==5 and auc.rho==-.5
    for r in pairs.itertuples():
        ax.scatter(r.dna_repair_contrast,r.proliferation_inhibition_auc,c=blue,s=19)
        ax.annotate(r.culture,(r.dna_repair_contrast,r.proliferation_inhibition_auc),xytext=(3,4),textcoords='offset points',size=7)
    ax.set(xlim=(-.012,.018),ylim=(.08,.39),xlabel='Depth- and cycle-adjusted contrast',ylabel='Proliferation inhibition AUC')
    fig.text(.025,.024,'Intervals use donor bootstrap resampling. In D, Spearman ρ = −0.50 (95% interval −1.00 to +1.00).',color=grey,size=7.6)
    finish(fig,SUP/'Figure_S16','DNA repair expression and measured irinotecan response')
if __name__=='__main__':
    for f in [frozen_plots,fig3,fig4,fig6,s8,s16,fig1]:
        f();print(f.__name__,flush=True)

