"""Supplemental figures built solely from tabulated readings and checks."""
from style import plt,np,blue,red,teal,gray,violet,ink,grid,light,panel,finish
from physical_figures import rows,array

def spectral():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.55,2.78),gridspec_kw=dict(width_ratios=[1.17,1,1]))
    fig.subplots_adjust(left=.072,right=.988,bottom=.19,top=.85,wspace=.40)
    panel(a,'a','Oscillation counts')
    panel(b,'b',r'Transfer $3\rightarrow20$ K')
    panel(c,'c',r'Transfer $20\rightarrow3$ K')
    a.set(xlabel='Temperature (K)',ylabel='Sum of peaks (T)',xlim=(1.46,6.32),ylim=(857,1046),
          xticks=[2,3,4,5,6],yticks=[875,925,975,1025])
    for y,ls in [(1000.964,'--'),(1031.34,':')]:
        a.axhline(y,lw=.98,color=ink,ls=ls)
    for ax,limit,ticks in [(b,2.7,[0,1,2]),(c,5.23,[0,1,2,3,4,5])]:
        ax.set(xlim=(-.03*limit,limit),ylim=(-.03*limit,limit),xticks=ticks,yticks=ticks,
               xlabel=r'Diagonal rms ($\Omega$)',ylabel=r'Friction rms ($\Omega$)')
        ax.plot([0,limit],[0,limit],color=gray,lw=.9,ls='--')
    for taper,col,m in [('1.0',blue,'o'),('0.6',red,'s'),('0.4',teal,'^'),('0.2',violet,'D')]:
        vals=rows('wave_fft',variant='primary',tukey=taper)
        assert len(vals)==7
        x,y=array(vals,'T_K','total_T')
        kw=dict(s=15,marker=m,edgecolor=col,facecolor='none',linewidth=.95,zorder=4)
        a.scatter(x,y,label=taper,**kw)
        for ax,T in [(b,3),(c,20)]:
            def scores(rule):
                return {r['spectrum_K']:float(r['rms']) for r in
                    rows('wave_transfer',source_K=str(T),tukey=taper,rule=rule)}
            d,q=scores('diagonal'),scores('friction')
            assert len(d)==7 and d.keys()==q.keys()
            assert max(d.values())<ax.get_xlim()[1] and max(q.values())<ax.get_ylim()[1]
            ax.scatter([d[t] for t in d],[q[t] for t in d],**kw)
    a.legend(ncol=2,fontsize=7,handletextpad=.07,columnspacing=.29,labelspacing=.20,
             loc='lower center',bbox_to_anchor=(.52,.007),borderaxespad=.18,title='Tukey fraction',
             title_fontsize=7)
    finish(fig,'spectral')

def well():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.54,2.64))
    fig.subplots_adjust(left=.078,right=.99,bottom=.19,top=.847,wspace=.46)
    panel(a,'a','Illumination sequence')
    panel(b,'b','Final state, longitudinal')
    panel(c,'c','Final state, Hall')
    a.set(ylabel=r'Density ($10^{12}$ cm$^{-2}$)',xlabel='Source panel',xlim=(-.43,3.45),
          ylim=(1.50,2.36),yticks=[1.6,1.8,2.0,2.2],xticks=range(4),xticklabels=list('abcd'))
    for j,t in enumerate('abcd'):
        for case,col,shift,mark,lab in [('primary',blue,-.085,'o','Two fields'),('twice',red,.108,'s','Twice the limits')]:
            sel=rows('well_count',panel=t,case=case)
            assert len(sel)==9
            v=[float(q['two_field_min']) for q in sel]
            q=next(q for q in sel if q['p_T']=='0.6' and q['c_T']=='1.2')
            y=float(q['two_field_min'])
            a.vlines(j+shift,min(v),max(v),color=col,lw=1.2)
            a.plot(j+shift,y,marker=mark,ls='none',color=col,mfc='white',ms=3.8,mew=.96,
                   label=lab if not j else None)
        a.plot([j-.28,j+.28],2*[float(q['n1_SdH'])],color=ink,lw=1.35,label='Lowest orbit' if not j else None)
    a.legend(loc='upper left',fontsize=6.7,borderaxespad=.28,labelspacing=.20,handletextpad=.24)
    for ax in (b,c):
        ax.set(xlim=(.455,1.345),xticks=[.5,.7,.9,1.1,1.3],xlabel='Field magnitude (T)')
    b.set(ylabel=r'$X$  ($\Omega$)',ylim=(108.7,146),yticks=[110,120,130,140])
    c.set(ylabel=r'$|Y|/B$  ($\Omega$/T)',ylim=(271,318),yticks=[280,290,300,310])
    for j,lab,col,ls in [('0','Lowest only',red,'--'),('1','Parallel layer',teal,'-')]:
        sel=rows('well_rows',panel='d',include_parallel=j)
        B,x,y,u,v=array(sel,'B_T','X','Y','pred_X','pred_Y')
        for ax,y0,y1 in [(b,x,u),(c,y/B,v/B)]:
            if j=='0':ax.plot(B,y0,'o',color=blue,ms=3.7,mfc='white',mew=1.05,zorder=4,label='Readings')
            ax.plot(B,y1,ls=ls,color=col,lw=1.4,label=lab)
    b.legend(loc='upper left',fontsize=6.7,borderaxespad=.25,labelspacing=.24,handletextpad=.3)
    finish(fig,'well')

def roots():
    fig,(a,b)=plt.subplots(1,2,figsize=(6.74,2.68))
    fig.subplots_adjust(left=.104,right=.984,bottom=.19,top=.84,wspace=.29)
    panel(a,'a','Light holes')
    panel(b,'b','Heavy holes')
    a.set(ylabel=r'Effective mobility (cm$^2$ V$^{-1}$ s$^{-1}$)',ylim=(-30,1770),yticks=[0,400,800,1200,1600])
    b.set(ylim=(440,807),yticks=[450,525,600,675,750])
    for ax in [a,b]:
        ax.set(xlim=(.61,9.37),xticks=[1,3,5,7,9],xlabel='Field magnitude (T)')
    for T,count,col,m in [('2','pub',blue,'o'),('3','central',red,'s')]:
        for sign,ls in [('1','-'),('-1','--')]:
            data=rows('point_inverse',T_K=T,counts=count,branch=sign)
            x,l,h=array(data,'B_T','mu1_cm2Vs','mu2_cm2Vs')
            for ax,v in [(a,l),(b,h)]:
                ax.plot(x,v,color=col,marker=m,ms=3.8,lw=1.24,ls=ls,mfc=col if sign=='1' else 'white',
                      label=T+' K, '+('+' if sign=='1' else '−')+' root')
    b.legend(loc='upper left',fontsize=7.2,borderaxespad=.23,handletextpad=.38,labelspacing=.3)
    finish(fig,'roots')

def coupling():
    q=rows('cancellation')
    B,x,y,Y,ud=array(q,'field_T','xx','bare_yy','shifted_yy','three_increment')
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.62,2.58))
    fig.subplots_adjust(left=.071,right=.989,bottom=.19,top=.84,wspace=.44)
    panel(a,'a','Same bar readings')
    panel(b,'b','Last field, 8.98 T')
    panel(c,'c','Increase from 1.02 T')
    a.set(xlim=(.62,9.38),xticks=[1,3,5,7,9],xlabel='Field (T)',ylabel=r'Resistance ($\Omega$)',
          ylim=(78,241),yticks=[90,125,160,195,230])
    for v,col,ls,m,txt in [(x,ink,'-','o','Bar, both models'),(y,blue,'--','s','Other axis, original'),
                           (Y,red,':','^','Other axis, shifted')]:
        a.plot(B,v,marker=m,ms=3.15,ls=ls,mfc='white',mew=.85,lw=1.12,color=col,label=txt)
    a.legend(loc='center',bbox_to_anchor=(.515,.43),handletextpad=.24,labelspacing=.22,fontsize=6.35)
    b.set(ylim=(87,243),yticks=[100,140,180,220],ylabel=r'$X_\theta(c)$  ($\Omega$)')
    c.set(ylim=(9,37.8),yticks=[10,15,20,25,30,35],ylabel=r'$X_\theta(c)-X_\theta(\ell)$  ($\Omega$)')
    theta=np.linspace(0,180,181)
    w=np.sin(np.deg2rad(theta))**2
    for ax in (b,c):
        ax.set(xlim=(-3,183),xticks=[0,45,90,135,180],xlabel='Current axis (deg)')
    for v,col,ls,label in [(y,blue,'-','Original'),(Y,red,'--','Shifted')]:
        z=x[-1]*(1-w)+v[-1]*w
        b.plot(theta,z,ls=ls,color=col,lw=1.42,label=label)
        z-=(x[0]*(1-w)+v[0]*w)
        c.plot(theta,z,ls=ls,color=col,lw=1.5)
    b.legend(loc='upper center',bbox_to_anchor=(.5,.87),fontsize=6.95,labelspacing=.28)
    idx=[0,60,120]
    c.plot(theta[idx],z[idx],'o',color=ink,mfc='white',ms=4.1,mew=1.15)
    c.annotate('',xy=(84,z[0]),xytext=(84,z[60]),arrowprops=dict(arrowstyle='<->',color=ink,lw=.8))
    c.text(91,.5*(z[0]+z[60]),r'$16.25\,\Omega$',color=ink,fontsize=7.1,ha='left',va='center')
    assert abs((z[0]-z[60])-ud[-1])<.00001
    finish(fig,'coupling')

if __name__=='__main__':
    coupling()
    spectral()
    well()
    roots()
