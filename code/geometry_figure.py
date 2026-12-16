"""Plot comparisons computed from the numerical mark readings, not source artwork."""
import csv
import numpy as np
from style import here,plt,ink,gray,red,blue,teal,light,panel,finish,grid

def rows(name):
    with (here/name).open(encoding='utf8') as f:return list(csv.DictReader(f))

def figure():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.25,2.36),gridspec_kw={'width_ratios':[1.07,1,1]})
    fig.subplots_adjust(wspace=.4,left=.058,right=.99)
    panel(a,'a','Matching the CSV')
    tests=rows('checked/series_match.csv')
    for key,style,col,label in [('2c_sheet','o',blue,'Sheet'),('S1c_bar','s',red,'Bar')]:
        data=sorted((float(v['T_K']),100*float(v['max_abs_log_ratio'])) for v in tests
                    if v['panel']==key and float(v['cutoff_T'])==0)
        t,d=np.array(data).T
        a.plot(t,d,style,color=col,mfc='white',mew=.85,ms=3.8,label=label)
        if key=='2c_sheet':
            i=d.argmin()
            a.plot(t[i],d[i],'o',ms=4.7,color=blue)
            a.annotate('10 K',(t[i],d[i]),xytext=(19,.09),ha='left',fontsize=7.3,
                       arrowprops=dict(arrowstyle='-',lw=.7,color=ink))
    a.set_xscale('log');a.set_yscale('log')
    a.set_xticks([2,10,50,200,400],['2','10','50','200','400'])
    a.set_yticks([.01,.1,1,10,100],['0.01','0.1','1','10','100'])
    a.minorticks_off()
    a.set_xlim(1.55,515);a.set_ylim(.011,690)
    a.legend(loc='center right',bbox_to_anchor=(1.05,.39),handlelength=1,handletextpad=.4,labelspacing=.2)
    a.set_xlabel('Temperature  (K)')
    a.set_ylabel(r'$100\,D_{\rm plot}$')
    inp=rows('checked/window_witnesses.csv')
    for ax,case,file,letter,head in [(b,'Fig4_grid','plot_2K.csv','b','2 K sheet, tensor pair'),
                                     (c,'FigS3_grid','plot_3K.csv','c','3 K bar, scalar pair')]:
        panel(ax,letter,head)
        ax.axhspan(-1,1,facecolor=light,zorder=-2)
        for t in [-1,1]:ax.axhline(t,lw=.72,color=teal,ls=(0,(2,2)))
        ax.axhline(0,color=gray,lw=.65)
        p=next(x for x in inp if x['case']==case)
        v=rows(file)
        t,x,w=np.array([[float(k[c]) for c in ['B_grid_T','X_ohm','W_ohm']] for k in v]).T
        r,q,C,D,h=[float(p[k]) for k in ['r','q','kappa_D0','D0','reduced_h']]
        f=t*t/(1+(q*t)**2)
        ex=np.sqrt(r*r+2*r*C*f+(D*f)**2)-x
        ew=t*(h-q*D*f)-w
        ax.plot(t,ex,'o-',ms=3.3,lw=.78,mfc='white',mew=.85,color=blue,label=r'$X$')
        ax.plot(t,ew,'^--',ms=3.5,lw=.78,mfc='white',mew=.8,color=red,label=r'$W$')
        ax.set_xticks([0,2,4,6,8,9]);ax.set_xlim(0,9.35)
        ax.set_yticks([-1,-.5,0,.5,1]);ax.set_ylim(-1.13,1.13)
        ax.set_xlabel('Magnetic field  (T)')
        if ax==b:ax.set_ylabel(r'Prediction $-$ reading  ($\Omega$)')
        if ax==b:ax.legend(loc='upper center',ncol=2,bbox_to_anchor=(.5,.965),columnspacing=1.)
    finish(fig,'geometry')
if __name__=='__main__':figure()
