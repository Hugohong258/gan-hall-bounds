from style import *
def get(file,*args):return read('checked',file,*args)
two=get('curves','model','two');T=get('tensor_points'); B=T['B_T']
three=get('simple','case','three_holes')
ls=get('least_residuals')
def data():
    fig,axs=plt.subplots(2,2,figsize=(7.02,3.95),sharex=True,gridspec_kw={'height_ratios':[.92,1.]})
    fig.subplots_adjust(hspace=.39,wspace=.23)
    for k,X in enumerate('XY'):
        a=axs[0,k];b=axs[1,k]
        panel(a,'ab'[k],['Even sheet resistance','Odd Hall resistance'][k])
        panel(b,'cd'[k],['Sheet residual','Hall residual'][k])
        a.plot(B,T['vdp_'+X],color=red,lw=1.45,zorder=2)
        a.plot(B,T['data_'+X],'o',mfc='white',mew=.85,mec=ink,ms=3.4,zorder=3)
        a.set_ylabel([r'$X$  ($\Omega$)',r'$Y$  ($\Omega$)'][k])
        if k==0:
            a.legend(['Tensor pair','Paired data'],loc='upper left',handlelength=1.2)
        if k==1:
            a.text(.96,.072,'55 field magnitudes',ha='right',color=gray,transform=a.transAxes,fontsize=7.25)
        a.set_xlim(-.12,9.15);b.set_xticks([0,2,4,6,8,9])
        b.axhspan(-1,1,facecolor=light,zorder=-2)
        for y in [-1,1]:b.axhline(y,lw=.72,color=teal,ls=(0,(2,2)))
        for j,(u,name,col,sty) in enumerate([(ls,'Isotropic LS',gray,':'),(two,'Isotropic minimax',blue,'--'),(T,'Two tensor channels',red,'-')]):
            b.plot(B,u['res_'+X],color=col,ls=sty,lw=[1.45,1.25,1.32][j],label=name)
        ids=[0,44,54] if k==0 else [44,54]
        b.plot(B[ids],T['res_'+X][ids],'o',mec=red,mfc='white',ms=3.8,zorder=6)
        b.set_ylim(-2.45,2.45);b.set_yticks([-2,-1,0,1,2]);b.set_xlabel('Magnetic field  (T)');b.set_ylabel(r'Prediction $-$ data  ($\Omega$)')
    fig.legend(*axs[1,0].get_legend_handles_labels(),ncol=3,loc='lower center',bbox_to_anchor=(.52,-.095),columnspacing=2.1)
    finish(fig,'fits')
def geometric():
    from geometry import Problem
    p=Problem(); a,b,r,D,A,C=map(float,[p.a,p.b,p.r,p.D,p.A,p.C])
    z=float(p.root().center())
    l=np.sqrt(float(p.z(p.A/p.C)));u=np.sqrt(float(p.zmax)); q0=np.sqrt(z)
    def draft(q):
        s=a*a*(1+b*b*q*q)/(b*b-a*a)
        return np.sqrt(np.maximum(0,s*(s/(1+s)*C-A))),D*s/q
    fig,(ax,bx,cx)=plt.subplots(1,3,figsize=(7.4,2.30),gridspec_kw={'width_ratios':[1.,1.,1.]})
    fig.subplots_adjust(wspace=.38,left=.063,right=.98)
    q=np.sort(np.r_[np.linspace(l,u,1000),q0]); G,H=draft(q); m=np.minimum(G,H)
    panel(ax,'a','Three fields')
    ax.fill_between(q*1.e3,0,m,color=light)
    ax.plot(q*1.e3,G,color=blue,label='Sheet data')
    ax.plot(q*1.e3,H,color=red,label='Hall data')
    x0=q0*1000;y0=draft(q0)[1]
    ax.plot(x0,y0,'o',mfc='white',mec=ink,ms=4.5,mew=1.25,zorder=6)
    ax.annotate('Joint upper limit',xy=(x0+.45,y0+.3),xytext=(94,25.8),ha='left',fontsize=7.05,arrowprops=dict(arrowstyle='->',lw=.75,color=ink))
    ax.set_xticks([80,90,100,110,120]);ax.set_ylim(0,32);ax.set_xlim(77,122);ax.set_xlabel(r'$q$  ($10^{-3}$ T$^{-1}$)');ax.set_ylabel(r'Bound on $P$  ($\Omega$)');ax.legend(loc='lower right')
    panel(bx,'b','Angular response')
    t=np.linspace(0,180,181)*np.pi/180.
    j=-1
    mx=T['xx'][j]/T['xx'][0]-1;my=T['yy'][j]/T['yy'][0]-1
    v=100*(mx*np.cos(t)**2+my*np.sin(t)**2)
    bx.plot(t*180/np.pi,v,color=teal,lw=1.7)
    bx.plot([0,180],[100*(T['data_X'][j]/T['data_X'][0]-1)]*2,ls='--',color=gray)
    bx.annotate('Isotropic reference',xy=(92,15.4),fontsize=7.15,ha='center',color=gray)
    bx.set(xlim=(0,180),ylim=(9.4,20.35),xticks=[0,45,90,135,180])
    bx.set_xlabel(r'Current angle  (degrees)');bx.set_ylabel('Magnetoresistance  (%)')
    bx.text(90,17.9,'Tensor pair',color=teal,fontsize=7.3,ha='center')
    bx.plot([0,60,120],v[[0,60,120]],ls='',marker='o',ms=4.5,mfc='white',mec=teal,mew=1.0,clip_on=False)
    panel(cx,'c','Minimum spread')
    t=np.linspace(0,b,151)
    y=100*(mx-my)*(t/b)**2*(1+b*b*z)/(1+t*t*z)
    from angular import identities
    f,_,_=identities(p)
    if abs(y[-1]-float(100*f(p.b).center()))>1.e-8: raise ArithmeticError('spread')
    cx.plot(t,y,color=ink,lw=1.35,label='All directions')
    cx.plot(t,.75*y,color=red,ls='--',lw=1.3,label='Three directions')
    cx.plot(b,y[-1],marker='o',color=ink,ms=3)
    cx.plot(b,.75*y[-1],marker='s',color=red,ms=3)
    cx.set(xlim=(0,9.5),ylim=(0,11.05),xticks=[0,3,6,9],yticks=[0,2,4,6,8,10])
    cx.legend(loc='upper left',fontsize=7.,handlelength=1.35,borderaxespad=.05)
    cx.set_xlabel('Magnetic field  (T)');cx.set_ylabel('Percentage points')
    finish(fig,'two_tests')
def robustness():
    S=get('shape')
    fig,(a,b)=plt.subplots(1,2,figsize=(6.91,2.28),sharey=True)
    fig.subplots_adjust(wspace=.15)
    for ax,key,fixed,title,c,xlabel,k in [(a,'eps_X','gain_Y','Tolerance sweep',blue,r'Common tolerance  ($\Omega$)','a'),(b,'gain_Y','eps_X','Hall calibration sweep',teal,'Hall multiplier','b')]:
        j=np.where(S[fixed]==1)[0];j=j[np.argsort(S[key][j])]
        x=S[key][j];y=S['lower'][j];panel(ax,k,title)
        ax.plot(x,y,color=c,lw=1.3,marker='o',ms=4.5,mfc='white',mew=1.15)
        ax.plot(1.,S['lower'][0],'o',color=red,ms=4.7,zorder=4)
        ax.set_ylim(.959,1.574);ax.set_xlabel(xlabel);ax.axhline(1,color=gray,ls=':',lw=.98)
        if k=='a':
            ax.set_ylabel('Required mobility ratio');ax.set_xlim(.365,1.11);ax.set_xticks([.4,.6,.8,1.,1.05],['0.4','0.6','0.8','1','1.05'])
        else:
            ax.set_xlim(.974,1.062);ax.set_xticks([.98,1,1.02,1.04,1.06]);ax.plot(1.053059190554,1,marker='s',color=ink,ms=4)
            ax.annotate('Isotropic fit\\nat 1.05306'.replace('\\n','\n'),xy=(1.053,1.025),xytext=(1.028,1.365),fontsize=7.0,arrowprops=dict(arrowstyle='->',lw=.7,color=ink))
    finish(fig,'robustness')
def density():
    data=get('envelope');x=data['tolerance_ohm']
    from certify import D0
    t=np.linspace(.6,2,2401);lo=float(D0)/np.min(data['dual_intercept'][:,None]+data['dual_slope'][:,None]*t,axis=0)
    hi=float(D0)/np.interp(t,x,data['primal_drift_lower'])
    fig,(a,b)=plt.subplots(1,2,figsize=(6.91,2.18));fig.subplots_adjust(wspace=.32)
    panel(a,'a','Isotropic hole density floor')
    a.plot(t,lo,lw=1.4,color=blue)
    a.plot(x,data['n_min_upper'],'o',mfc='white',mec=teal,ms=3.15,mew=.8)
    a.plot([1],[4.22649416385],marker='o',color=red,ms=4)
    a.set_ylabel(r'$N_{\min}$  ($10^{13}$ cm$^{-2}$)')
    a.set_xlabel(r'Common tolerance  ($\Omega$)');a.set_xlim(.56,2.04);a.set_ylim(3.4,10)
    a.text(1.1,7.8,'43 feasible spectra',fontsize=7.35,color=teal)
    a.text(1.1,6.7,'Lower envelope',fontsize=7.35,color=blue)
    panel(b,'b','Width of the enclosure')
    b.plot(t,1.e3*(hi/lo-1),lw=.87,color=teal);b.set_xlim(.56,2.04);b.set_ylim(0,1.)
    b.set_ylabel(r'Relative width  ($10^{-3}$)');b.set_xlabel(r'Common tolerance  ($\Omega$)')
    finish(fig,'density')
def fixed():
    fig=plt.figure(figsize=(7.,2.22))
    gs=fig.add_gridspec(1,3,width_ratios=[1.,1.,1.34],wspace=.49)
    a,b,c=[fig.add_subplot(gs[i]) for i in range(3)]
    delta=float(get('angular')['spread_pp_lower'][54])
    ang=np.linspace(0.,2*np.pi,601)
    for ax,tag,title in [(a,'a','Fixed current axes'),(b,'b','Doubled angles')]:
        ax.set_title('('+tag+')  '+title,loc='left',pad=6.4)
        ax.plot(np.cos(ang),np.sin(ang),color='#8da6b2',lw=.75)
        ax.set(aspect='equal',anchor='N',xlim=(-1.27,1.27),ylim=(-1.50,1.42))
        ax.axis('off')
    colors=[red,teal,blue]
    for k,t in enumerate(np.arange(3)*np.pi/3):
        u,v=np.cos(t),np.sin(t)
        a.plot([-u,u],[-v,v],lw=1.5,c=colors[k])
        a.plot([u],[v],'o',c=colors[k],ms=4)
        a.text(1.23*u,1.22*v+(.09 if k else -.23),str(k*60)+r'$^\circ$',fontsize=7.3,ha='center',va='center',color=colors[k])
    a.plot(0,0,'o',mec=ink,mfc='white',mew=.85,ms=3.4,zorder=6)
    # Largest eigenvalue aligned with the horizontal current direction.
    p=np.array([0.,2*np.arctan(np.sqrt(2.)),2*np.pi-2*np.arctan(np.sqrt(2.))])
    x,y=np.cos(p),np.sin(p)
    b.fill(x,y,facecolor='#e8f2f5',edgecolor=ink,lw=.85)
    for i in range(3):b.plot(x[i],y[i],'o',color=colors[i],ms=4.,zorder=6)
    b.annotate('',xy=(1.,0),xytext=(-1/3,0),arrowprops={'arrowstyle':'<->','lw':.95,'color':ink,'shrinkA':.3,'shrinkB':.3})
    b.text(.25,.19,r'$4/3$',ha='center',va='center',color=ink,fontsize=7.5)
    b.text(0,-1.26,r'$K=1.5$',ha='center',va='center',fontsize=7.2)
    panel(c,'c','Last-field guarantee')
    k=np.linspace(1.,4.,501)
    c.axhline(delta*.75,c=gray,lw=1.05,ls='--')
    c.plot(k,delta*3/(3+k),c=teal,lw=1.5)
    c.text(2.,6.94,'Axes adjusted',color=gray,fontsize=7.0)
    c.text(2.52,5.2,'Fixed axes',color=teal,fontsize=7.0)
    c.plot(1.5,delta*2/3,'o',c=red,mec='white',ms=5,mew=.65)
    c.annotate('5.975',xy=(1.5,delta*2/3),xytext=(1.24,4.75),color=red,fontsize=7.2,arrowprops={'arrowstyle':'-','lw':.65,'color':red})
    c.set(xlim=(.94,4.06),ylim=(3.58,7.48),xticks=[1,1.5,2,3,4],yticks=[4,5,6,7],
          xlabel=r'Zero-field ratio cap $K_0$',ylabel='Percentage points')
    finish(fig,'fixed')
if __name__=='__main__':data();geometric();robustness();density();fixed()
