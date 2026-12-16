"""Sample C measurements and lower envelopes. All plots use raw ohms."""
from style import plt,np,blue,red,teal,gray,violet,ink,grid,light,panel,finish
from physical_figures import rows,array

def shapecheck():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.52,2.65))
    fig.subplots_adjust(left=.077,right=.991,bottom=.18,top=.843,wspace=.44)
    panel(a,'a','Sample C, 14 min')
    panel(b,'b','Minimum tolerance')
    panel(c,'c','Withheld fields')
    a.set(xlim=(.53,2.84),xticks=[.6,1.2,1.8,2.4],ylim=(-677,865),yticks=[-600,-300,0,300,600],
          xlabel=r'Even $X$  (k$\Omega$)',ylabel=r'Odd $Y/B$  ($\Omega$/T)')
    for j,m,col in [('1','o',blue),('2','s',red)]:
        r=rows('sample_c_pairs',scan='43',channel=j)
        B,X,Y=array(r,'B','X','Y')
        X=X/1000
        assert len(X)==11
        y=Y/B
        a.plot(X[[0,-1]],y[[0,-1]],color=col,ls='--',lw=1)
        a.plot(X,y,marker=m,mfc='white',color=col,ls='none',ms=3.7,mew=.92,
               label='Readout '+j,zorder=4)
        a.plot(X[[0,4,-1]],y[[0,4,-1]],marker=m,mfc=col,color=col,ls='none',ms=4.3,zorder=6)
    a.legend(fontsize=6.8,loc='upper right',handletextpad=.05,borderaxespad=.15,labelspacing=.2)
    b.set(xlim=(-1.2,51.5),xticks=[0,10,20,30,40,50],ylim=(-1,45),yticks=[0,10,20,30,40],
          xlabel='Illumination time (min)',ylabel=r'Peak error  ($\Omega$)')
    b.axvline(14,color=gray,ls=':',lw=.88,zorder=-1)
    def curve(key):
        return array(rows('sample_c_profile',group=key,grid='main'),'minute','E_upper')
    x,j=curve('joint')
    p=np.maximum(curve('pair1')[1],curve('pair2')[1])
    s=np.maximum.reduce([curve(i)[1] for i in ['X1','Y1','X2','Y2']])
    assert len(x)==44 and min(j-p)>-1e-8 and min(p-s)>-1e-8
    for y,col,m,lab,ls in [(j,ink,'o','One scale','-'),(p,teal,'s','One per readout','--'),
                            (s,red,'^','One per trace',':')]:
        b.plot(x,y,color=col,ls=ls,lw=1.1,marker=m,ms=2.65,mew=.76,mfc='white',label=lab)
    b.legend(loc='upper right',fontsize=6.15,borderaxespad=.2,labelspacing=.16,handlelength=1.34,
             handletextpad=.28)
    c.set(xlim=(-.6,40),ylim=(-.6,40),xticks=[0,10,20,30,40],yticks=[0,10,20,30,40],
          xlabel=r'Own scale rms  ($\Omega$)',ylabel=r'Carried scale rms  ($\Omega$)')
    c.plot([0,40],[0,40],ls='--',lw=.82,color=gray)
    for target,m,col in [('1','o',blue),('2','s',red)]:
        def scores(key):
            r=rows('sample_c_transfer',target=target,rule=key)
            return array(r,'minute','rms')
        x,u=scores('own')
        xx,v=scores('carry')
        assert np.array_equal(x,xx) and len(u)==44
        c.plot(u,v,ls='none',marker=m,color=col,mfc='none',ms=3.65,mew=.87,
               label=r'$%d\rightarrow%s$'%(3-int(target),target))
        c.plot(u[x==14],v[x==14],ls='none',marker=m,color=col,ms=4.6)
    c.legend(loc='lower right',fontsize=7.2,handletextpad=.02,borderaxespad=.26,labelspacing=.20)
    finish(fig,'rawbar')
if __name__=='__main__':shapecheck()
