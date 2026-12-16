"""Figures from recomputed tables and response functions, with no imported artwork."""
import csv
from style import here, np, plt, ink, blue, red, teal, gray, violet, grid, light, panel, finish
from density import CONV

def table(file):
    with (here/(file+'.csv')).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))
def rows(file,**where):
    return [row for row in table('checked/'+file) if all(row[k]==v for k,v in where.items())]
def array(data,*keys):
    return np.array([[float(r[k]) for k in keys] for r in data]).T
def matrices(spec,B):
    r=rows('bar_split_witnesses',case=spec)[0]
    x,y,z=0.,0.,0.
    for j in ('1','2'):
        a,b,h=map(float,(r['A'+j+'x'],r['A'+j+'y'],r['h'+j]))
        den=a*b+(h*B)**2
        x+=b/den
        y+=a/den
        z+=h*B/den
    den=x*y+z*z
    return y/den,z/den,x/den
def scalar(spec,B):
    r=rows('bar_scalar',model=spec)[0]
    a,b=float(r['alpha']),float(r['beta'])
    h,k=float(CONV)/np.array([float(r['f1_T']),float(r['f2_T'])])
    x=(B/9)**2
    m=float(r['mu1_zero'])/1e4/(1+a*x)
    n=float(r['mu2_zero'])/1e4/(1+b*x)
    Z=1/(m/h/(1+1j*B*m)+n/k/(1+1j*B*n))
    return Z.real,Z.imag,m/n

def orbit():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.32,2.45),
            gridspec_kw={'width_ratios':[1,1,1.17]})
    fig.subplots_adjust(left=.06,right=.99,wspace=.44)
    B,X,Y=array([r for r in table('chang_bar') if r['T_K']=='3'],'B_T','X_ohm','Y_ohm')
    TX,TY,_=matrices('3K_central',B)
    MX,MY,_=scalar('scalar4',B)
    for ax,let,title,rt,rs in [(a,'a','Longitudinal',TX-X,MX-X),(b,'b','Hall',TY-Y,MY-Y)]:
        panel(ax,let,title)
        ax.set(xlim=(.5,9.5),ylim=(-2.14,2.14),xticks=[1,3,5,7,9],yticks=[-2,-1,0,1,2])
        ax.axhspan(-1,1,fc=light,zorder=-4)
        ax.axhline(0,color=gray,lw=.6)
        ax.plot(B,rt,'o-',lw=1.05,ms=4,mfc='white',color=blue,label='Constant tensors')
        ax.plot(B,rs,'s--',lw=1.0,ms=3.3,mfc='white',color=red,label='Variable scalars')
        ax.set_xlabel('Magnetic field  (T)')
    a.set_ylabel(r'Prediction $-$ reading  ($\Omega$)')
    a.legend(loc='lower center',bbox_to_anchor=(.5,.02),labelspacing=.24,handletextpad=.5,fontsize=6.9)
    panel(c,'c','Required orbit sum')
    E,F=array(rows('bar_curve'),'error_ohm','sum_min_T')
    c.set(xlim=(.43,2.06),ylim=(931,1044),xticks=[.5,1,1.5,2],yticks=[940,960,980,1000,1020,1040])
    c.axhspan(935,987,fc='#edf0f5',zorder=-5)
    c.axhline(961,lw=.9,color=violet,ls=(0,(3,2)))
    c.axvline(1,lw=.75,color=gray,ls=(0,(1.5,2.5)))
    c.plot(E,F,color=blue,lw=1.6)
    c.plot(1,F[50],'o',color=blue,ms=4)
    c.text(1.08,1007,'1001 T',color=blue,fontsize=7.3)
    c.text(.49,948,'961 T',color=violet,fontsize=7.2)
    c.annotate('983.2 T',(1,983.195),xytext=(.485,970),ha='left',color=red,fontsize=7.1,
            arrowprops=dict(arrowstyle='-',color=red,lw=.7,shrinkB=3))
    c.plot(1,983.195,'D',ms=4.1,color=red,mfc='white',mew=1.)
    c.set_xlabel(r'Base tolerance  ($\Omega$)')
    c.set_ylabel(r'$f_1+f_2$  (T)',labelpad=1)
    finish(fig,'orbits')

def direction():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.4,2.56),
              gridspec_kw={'width_ratios':[1.07,1.,.95]})
    fig.subplots_adjust(left=.06,right=.99,wspace=.45)
    panel(a,'a','Two fits at 8.98 T')
    w=np.linspace(0,180,361)
    X,Y,Z=matrices('upper_pair_expanded',8.98)
    s,_,_=scalar('upper4',8.98)
    a.plot(w,X*np.cos(np.deg2rad(w))**2+Z*np.sin(np.deg2rad(w))**2,color=blue)
    a.plot([0,180],[s,s],'--',color=red)
    angles=np.array([0,60,120])
    a.plot(angles,X*np.cos(np.deg2rad(angles))**2+Z*np.sin(np.deg2rad(angles))**2,
           'o',mfc='white',ms=4.7,mew=1,color=blue)
    a.text(90,209,'Variable scalars',ha='center',color=red,fontsize=7.1)
    a.text(90,156,'Constant\ntensors',ha='center',color=blue,fontsize=7.1)
    a.set(xlim=(-4,184),ylim=(88,238),xticks=[0,60,120,180],yticks=[100,130,160,190,220])
    a.set_xlabel('Current direction  (deg)')
    a.set_ylabel(r'Even sheet resistance  ($\Omega$)')
    panel(b,'b','Three-direction test')
    v={r['case']:r for r in rows('bar_direction')}
    labels=['Orbit ranges','Common scale','Gain + geometry','5% density shifts','Double widths, 2 Ω']
    y=[4,3,2,1,0]
    for i,(name,tag) in enumerate(zip(labels,['expanded','expanded','calibration','transfer_5pct','wide'])):
        x=float(v[tag]['common_free_triple_lower_ohm' if i==1 else 'triple_lower_ohm'])
        col=blue if i==0 else (violet if i==1 else teal)
        b.plot([0,x],[y[i]]*2,color=col,lw=2)
        b.plot(x,y[i],'o',color=col,ms=3.7)
        b.text(x+3,y[i],f'{x:.1f}',va='center',fontsize=7.1,color=col)
        b.text(0,y[i]+.23,name,va='bottom',fontsize=7.1)
    b.set(xlim=(-1,102),ylim=(-.5,4.86),xticks=[0,25,50,75,100],yticks=[])
    b.spines['left'].set_visible(False)
    b.set_xlabel(r'Spread lower bound  ($\Omega$)')
    panel(c,'c','Isotropic alternative')
    B=np.linspace(1.8,9,170)
    for tag,col,ls,title in [('scalar3',violet,'--','3 parameters'),('scalar4',red,'-','4 parameters')]:
        ratio=scalar(tag,B)[2]
        c.plot(B,ratio/ratio[0],ls,color=col,label=title)
    upper=1-float(rows('bar_mobility_ratio',case='expanded')[0]['relative_fall_percent_lower'])/100
    c.plot([9,9],[upper,1.0],color=ink,lw=2.2,alpha=.78,solid_capstyle='butt')
    c.plot(9,upper,'_',ms=6,mew=1.2,color=ink)
    c.text(8.45,.938,'Excluded\nat 9 T',fontsize=6.9,ha='right',va='center')
    c.set(xlim=(1.5,9.45),ylim=(.49,1.04),xticks=[1.8,4,6,8,9],yticks=[.6,.7,.8,.9,1.])
    c.set_xticklabels(['1.8','4','6','8','9'])
    c.legend(loc='lower left',bbox_to_anchor=(-.02,-.015),labelspacing=.35,handletextpad=.45)
    c.set_xlabel('Magnetic field  (T)')
    c.set_ylabel(r'$\mu_1/\mu_2$ relative to 1.8 T',labelpad=2)
    finish(fig,'direction')

def oxide():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.31,2.44),gridspec_kw={'width_ratios':[1.19,1,1]})
    fig.subplots_adjust(left=.065,right=.99,wspace=.4)
    panel(a,'a','Common field scale')
    ix=np.arange(5)[::-1]
    common=rows('oxide_common',interface='110',T_K='10',first_T='1',last_T='14',field_box_T='0.05')[0]
    lo,hi=[1e3*float(common[v+'_at_0.12_T-2']) for v in ['lo','hi']]
    a.axvspan(lo,hi,fc=light,zorder=-4)
    for face,col,offset,mark in [('110',teal,.14,'o'),('001',violet,-.14,'s')]:
        tab=rows('oxide_individual',interface=face,T_K='10',first_T='1',last_T='14',field_box_T='0.05')
        for r,i in zip(tab,ix,strict=True):
            ll,hh=[1e3*float(r[v+'_at_0.12_T-2']) for v in ['lo','hi']]
            a.plot([ll,hh],[i+offset]*2,'-',marker=mark,color=col,lw=1.45,ms=2.8,
                    label='('+face+')' if i==4 else None)
    a.set(ylim=(-.48,5.18),xlim=(-.12,4.78),xticks=[0,1,2,3,4],yticks=ix)
    a.set_yticklabels(list('ABCDE'))
    a.legend(loc='upper center',ncol=2,columnspacing=1.1,handletextpad=.6,
             bbox_to_anchor=(.5,1.027),fontsize=7.15)
    a.set_ylabel('Microbridge')
    a.set_xlabel(r'Allowed $q^2$  ($10^{-3}$ T$^{-2}$)')
    for ax,lab,face in [(b,'b','001'),(c,'c','110')]:
        panel(ax,lab,'('+face+')  held-out bridges')
        for br,col,mark,ln in [('B',blue,'o','-'),('D',red,'s','--')]:
            data=rows('oxide_heldout',interface=face,bridge=br)
            B,P,T=array(data,'B_T','MR_pred_pp','MR_read_pp')
            ax.plot(B,P,ln,color=col,lw=1.27,label=br+' predicted')
            ax.plot(B,T,mark,color=col,mfc='white',ms=3.4,mew=.8,label=br+' measured')
        ax.set(xlim=(.4,14.6),ylim=(-.45,11.85),xticks=[1,4,7,10,14],yticks=np.arange(0,11,2))
        ax.set_xlabel('Magnetic field  (T)')
        ax.set_ylabel('Magnetoresistance  (%)',labelpad=2)
    b.legend(loc='upper left',bbox_to_anchor=(-.023,1.02),fontsize=6.9,labelspacing=.27,handletextpad=.48)
    finish(fig,'oxide')

def sheet():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.36,2.46),gridspec_kw={'width_ratios':[1,1,1.1]})
    fig.subplots_adjust(left=.06,right=.99,wspace=.36)
    u=rows('window_witnesses',case='Fig4_grid')[0]
    B,X,W=array(table('plot_2K'),'B_grid_T','X_ohm','W_ohm')
    r,q,C,D,h=[float(u[k]) for k in ['r','q','kappa_D0','D0','reduced_h']]
    f=B**2/(1+(q*B)**2)
    XT=np.sqrt(r**2+2*r*C*f+(D*f)**2)
    WT=B*(h-q*D*f)
    v=.106856365;d=.92184569
    g=B**2/(1+(v*B)**2)
    XS=332.518145+(d+.38652797)*g
    WS=B*(18.16724555-26.79+d/v-v*d*g)
    for ax,l,title,pred1,pred2 in [(a,'a','Sheet residuals',XT-X,XS-X),(b,'b','Hall residuals',WT-W,WS-W)]:
        panel(ax,l,title)
        ax.axhline(0,color=gray,lw=.6)
        ax.plot(B,pred1,'o-',ms=3.2,mfc='white',mew=.78,color=blue,lw=.83,label='Tensor pair')
        ax.plot(B,pred2,'s--',ms=2.85,mew=.75,mfc='white',color=red,lw=.83,label='Added term')
        ax.set(xlim=(.2,9.38),ylim=(-.63,.73),xticks=[1,3,5,7,9],yticks=[-.5,-.25,0,.25,.5])
        ax.set_xlabel('Magnetic field  (T)')
    a.set_ylabel(r'Prediction $-$ reading  ($\Omega$)')
    a.legend(loc='upper left',fontsize=6.9,handletextpad=.42,bbox_to_anchor=(0,1.03),labelspacing=.2)
    panel(c,'c','Referred to 0.55 T')
    # In a realization with R0=rI and diagonal C, form the ACTUAL
    # ratio at B divided by the directional value at the reference.
    w=np.linspace(0,180,361)
    l=.55**2/(1+(.55*q)**2)
    coeff=C+np.sqrt(C*C-D*D)*np.cos(2*np.deg2rad(w))
    spread=100*coeff*(f[-1]-l)/(r+coeff*l)
    background=100*((XS[-1]/XS[0])-1)
    c.plot(w,spread,color=blue)
    c.axhline(background,color=red,ls='--',lw=1.15)
    c.plot([0,60,120],spread[[0,120,240]],'o',mew=1.,mfc='white',ms=4.3,color=blue)
    c.set(xlim=(-5,185),ylim=(0,32),xticks=[0,60,120,180],yticks=[0,5,10,15,20,25,30])
    c.set_xlabel('Current direction  (deg)')
    c.set_ylabel('Fractional change at 9 T  (%)',labelpad=2)
    finish(fig,'sheet')

if __name__=='__main__':
    orbit()
    direction()
    oxide()
    sheet()
