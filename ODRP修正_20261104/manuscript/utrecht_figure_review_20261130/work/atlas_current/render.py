"""Typeset current Atlas screenshots with three native, vector data displays."""
from pathlib import Path
import json,hashlib
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator
from PIL import Image

HERE=Path(__file__).resolve().parent
W,H=183,246
def render(pdf_path):
    s=json.loads((HERE/'live_source.json').read_text('utf8'))
    pal=s['palette']; ink=pal['ink']; muted=pal['muted']; accent=pal['accent']; copper=pal['plot-copper']
    style={'font.family':'Arial','font.size':8,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':pal['plot-axis'],
           'xtick.color':muted,'ytick.color':muted,'axes.spines.right':False,'axes.spines.top':False,
           'axes.linewidth':.55,'lines.linewidth':.8,'xtick.major.width':.5,'ytick.major.width':.5,
           'xtick.major.size':2.2,'ytick.major.size':2.2,'xtick.labelsize':7.2,'ytick.labelsize':7.2,
           'axes.labelsize':7.9,'pdf.fonttype':42,'savefig.facecolor':'white'}
    with mpl.rc_context(style):
        fig=plt.figure(figsize=(W/25.4,H/25.4))
        def label(x,y,s,size=8,color=ink,bold=False,serif=False,**kw):
            return fig.text(x/W,1-y/H,s,ha='left',va='center',fontsize=size,color=color,
                       weight='bold' if bold else 'normal',family='Palatino Linotype' if serif else 'Arial',**kw)
        def heading(x,y,letter,title):
            label(x,y,letter,11,accent,True)
            label(x+6,y,title,11.2,ink,True,True)
        def axmm(x,y,width,height):
            return fig.add_axes((x/W,1-(y+height)/H,width/W,height/H))
        def snap(record,x,top,width):
            path=HERE/record['filename']
            assert hashlib.sha256(path.read_bytes()).hexdigest()==record['sha256']
            with Image.open(path) as img:
                height=width*img.height/img.width
                ax=axmm(x,top,width,height)
                ax.imshow(img.convert('RGB'),interpolation='none',aspect='auto')
                ax.axis('off')
        def symbol(x,y,color,mark,filled=True):
            fig.add_artist(Line2D([x/W],[1-y/H],transform=fig.transFigure,marker=mark,ls='',
                                  markerfacecolor=color if filled else 'white',markeredgecolor=color,ms=4.1,mew=.8))
        label(4,5.4,'Figure 6',9,accent,True)
        label(23,5.4,'PharmState Atlas',14.5,ink,True,True)
        heading(4,15,'A','Drug profiles and evidence search')
        snap(s['captures'][0],4,19.3,175)
        heading(4,118,'B','DNA repair expression in colorectal tumor organoids')
        snap(s['captures'][1]['summary_capture'],4,122.5,175)
        # Keep the same two-predictor encodings as in the live model comparison.
        label(5,152,'Irinotecan signature',8.5,ink,True)
        label(5,157.4,'GDSC sig-20898',7.8,muted)
        symbol(6.1,168,accent,'o',False);label(10,168,'RNA depth',7.5)
        symbol(6.1,174,copper,'D');label(10,174,'RNA depth + cell cycle',7.5)
        pairs=sorted(s['captures'][1]['pairs'],key=lambda d:d['donor'])
        assert len(pairs)==s['case_counts'][0] and len({r['unit'] for r in pairs})==len(pairs)
        ax=axmm(62,149.5,111.5,29.5)
        ax.axvline(0,ls=(0,(2,2)),lw=.55,c=pal['plot-axis'])
        for i,r in enumerate(pairs):
            ax.plot([r['depth'],r['depth_cycle']],[i]*2,color='#93897F',lw=1.05,zorder=1)
            ax.scatter(r['depth'],i,s=19,facecolor='white',edgecolor=accent,lw=.85,zorder=2)
            ax.scatter(r['depth_cycle'],i,s=12,c=copper,marker='D',edgecolor=copper,lw=.3,zorder=3)
        ax.set(yticks=range(len(pairs)),yticklabels=[r['donor'] for r in pairs],ylim=(len(pairs)-.46,-.55),xlim=(-.009,.0207))
        ax.set_xticks([-.005,0,.005,.010,.015,.020],['−0.005','0','0.005','0.010','0.015','0.020'])
        ax.tick_params(axis='y',length=0,pad=4.2);ax.spines['left'].set_visible(False)
        ax.set_xlabel('High minus low DNA repair expression, mean log1p(CP10k)',labelpad=2.6)
        heading(4,195,'C','Indexed evidence records')
        heading(94,195,'D','Irinotecan response in pancreatic PDOs')
        # The bar is scaled to the live all-records denominator. Its key is in record units.
        groups=list(s['record_groups'].values());total=s['record_total'];assert sum(groups)==total
        colors=[accent,pal['plot-sage'],pal['plot-blue']]
        label(5,203,f'{total:,} records across the atlas',8.5,ink,True)
        left=5
        for n,col in zip(groups,colors):
            ww=77*n/total
            fig.add_artist(Rectangle((left/W,1-210/H),ww/W,3.4/H,transform=fig.transFigure,fc=col,ec='white',lw=.65))
            left+=ww
        for i,(name,n,col) in enumerate(zip(['Comparisons and controls','Culture-level signature scores','Drug response measurements'],groups,colors)):
            y=216.4+6*i
            symbol(6.2,y,col,'s');label(10,y,name,7.7)
            fig.text(82/W,1-y/H,str(n),size=8.5,weight='bold',ha='right',va='center',color=ink)
        label(94,201.5,f"72-hour assay, {len(s['assay']['points'])} of {s['assay']['registered']} Krieger lines evaluable",7.8,muted)
        ax=axmm(111,207,62,24.8)
        ax.axvline(0,color=pal['plot-axis'],lw=.6,ls=(0,(2,2)))
        for r in s['assay']['points']:
            line=r['line']
            ax.scatter(r['x'],r['y'],s=19,c=accent,zorder=3)
            ax.annotate(line,(r['x'],r['y']),xytext=((-3.4,4.5) if line=='p100' else (3.2,3.5)),
                        textcoords='offset points',ha='right' if line=='p100' else 'left',fontsize=7.4,color=ink)
        ax.set(xlim=(-.0103,.0168),ylim=(.088,.387))
        ax.set_xticks([-.01,0,.01],['−0.01','0','0.01']);ax.set_yticks([.1,.2,.3],['0.10','0.20','0.30'])
        ax.set_xlabel('Adjusted DNA repair contrast',labelpad=2.5)
        ax.set_ylabel('Proliferation inhibition AUC',fontsize=7.5,labelpad=3.1)
        fig.canvas.draw()
        renderer=fig.canvas.get_renderer()
        for t in [*fig.texts,*[z for axis in fig.axes for z in [axis.xaxis.label,axis.yaxis.label,*axis.texts]]]:
            if not t.get_text():continue
            b=t.get_window_extent(renderer);assert b.x0>=0 and b.x1<=fig.bbox.width+1 and b.y0>=0 and b.y1<=fig.bbox.height+1,t.get_text()
        fig.savefig(pdf_path,format='pdf',metadata={'Title':'Figure 6. PharmState Atlas','Subject':'Current live English interface, indexed evidence and line-matched irinotecan response'})
        plt.close(fig)
if __name__=='__main__':render(HERE/'Figure_6.pdf')

