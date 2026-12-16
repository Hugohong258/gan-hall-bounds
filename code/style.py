"""Journal-size vector plots. No external plotting style or external fonts."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import csv
here=Path(__file__).resolve().parent
out=here.parent/'figures'
out.mkdir(exist_ok=True)
ink='#172b41'; dark='#25364c'; blue='#185b9d'; teal='#00746b'; red='#bc4526'; gold='#9b6700';violet='#765495'
gray='#65727e';grid='#d6dfe5';light='#e6f2f1'
mpl.rcParams.update({'font.size':8.0,'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':ink,'xtick.color':dark,'ytick.color':dark,'text.color':ink,'axes.edgecolor':gray,'axes.labelsize':8.2,'axes.linewidth':.65,'axes.titleweight':'bold','axes.titlesize':8.6,'xtick.labelsize':7.25,'ytick.labelsize':7.25,'legend.fontsize':7.2,'legend.frameon':False,'legend.handlelength':1.65,'xtick.major.size':2.8,'ytick.major.size':2.8,'xtick.minor.size':1.9,'ytick.minor.size':1.9,'lines.linewidth':1.4,'lines.markersize':3.4,'savefig.pad_inches':.035,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','pdf.compression':8,'axes.unicode_minus':True})
def panel(ax,label,title):
    ax.set_title('('+label+')  '+title,loc='left',pad=6.4)
    ax.grid(which='major',axis='y',linestyle='-',lw=.43,color=grid,zorder=-2)
    ax.set_axisbelow(True)
def finish(fig,name):
    fig.savefig(out/(name+'.pdf'),bbox_inches='tight',metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None,'Title':name})
    plt.close(fig)
def read(folder,file,field=None,value=None):
    with (here/folder/(file+'.csv')).open(encoding='utf-8') as f:
        rows=[r for r in csv.DictReader(f) if not field or r[field]==value]
    return {k:np.array([float(r[k]) if r[k] else np.nan for r in rows]) for k in rows[0] if all(isnum(r[k]) for r in rows)}
def isnum(v):
    try:float(v);return True
    except (ValueError,TypeError):return False
