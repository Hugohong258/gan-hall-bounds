"""Rebuild the count, holdback and sensitivity figures from derived values."""
from style import plt, np, blue, red, teal, gray, violet, ink, grid, light, panel, finish
from physical_figures import rows,table,array
from density import CONV,DENS
from record_check import bar

def counts():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.36,2.49),gridspec_kw={'width_ratios':[1,1,1.11]})
    fig.subplots_adjust(left=.067,right=.99,bottom=.18,top=.84,wspace=.43)
    panel(a,'a','Longitudinal resistance')
    panel(b,'b','Hall slope from origin')
    panel(c,'c','Total sheet density')
    for axis in (a,b):
        axis.set(xlim=(.5,9.5),xticks=[1,3,5,7,9],xlabel=r'Magnetic field (T)')
    a.set(ylim=(180,249),yticks=[190,200,210,220,230,240],ylabel=r'$X$  ($\Omega$)')
    b.set(ylim=(13.2,20.3),yticks=[14,15,16,17,18,19,20],ylabel=r'$Y/B$  ($\Omega$/T)')
    for T,col,mark,ls,name in [(2,blue,'o','-','2 K, journal'),(3,red,'s','--','3 K, preprint')]:
        B,X,Y=np.array(bar(T),float)
        vals=rows('positive_witness',T_K=str(T),cap_T='0')
        F=np.linspace(.65,9.24,240)
        z=1/sum(1/(float(q['h'])*(1.e4/float(q['mu_cm2Vs'])+1j*F)) for q in vals)
        for ax,v,w,e in [(a,X,z.real,np.ones(len(B))),(b,Y/B,z.imag/F,1/B)]:
            ax.plot(F,w,ls,color=col,lw=1.2)
            ax.errorbar(B,v,yerr=e,marker=mark,ls='none',mfc='white',mec=col,mew=.95,
                        elinewidth=.75,capsize=1.65,ms=3.6,color=col,label=name,zorder=3)
    a.legend(loc='lower right',fontsize=6.9,numpoints=1,borderaxespad=.3,handletextpad=.05)
    c.set(xlim=(4.12,5.96),xticks=[4.25,4.75,5.25,5.75],xlabel=r'$N$  ($10^{13}$ cm$^{-2}$)',
          ylim=(-.75,2.85),yticks=[])
    c.spines['left'].set_visible(False)
    for r,T,col,lab in [(2,2,blue,'2 K'),(.84,3,red,'3 K')]:
        low,high=((4.39,4.71) if T==2 else (float(DENS)*935,float(DENS)*987))
        c.fill_between([low,high],r-.40,r+.40,facecolor=col,alpha=.14,linewidth=0)
        c.vlines([low,high],r-.40,r+.40,color=col,lw=.55,alpha=.7)
        c.text(4.13,r+.31,lab,color=col,weight='bold',va='center',ha='left',fontsize=7.7)
        c.text((low+high)/2,r+.55,'SdH',fontsize=6.8,ha='center',va='center',color=col)
        rr=rows('record_limits',T_K=str(T),case='nominal')[0]
        iso=float(rows('positive',T_K=str(T),cap_T='0')[0]['n_1e13'])
        for j,(marker,key,x) in enumerate([('v','Hall',float(rr['Hall_T'])*float(DENS)),
                    ('D','Two tensors',float(rr['tensor_min_1e13'])),('o','Isotropic',iso)]):
            y=r-.29+.29*j
            c.plot([x,5.91],[y,y],lw=.65,color=gray,zorder=0)
            c.plot(x,y,marker,ms=4.2,mfc=col if j!=1 else 'white',color=col,
                 label=key if T==2 else None,zorder=4)
    c.legend(ncol=2,loc='lower center',bbox_to_anchor=(.5,-.027),fontsize=6.7,
             handletextpad=.15,columnspacing=.3,labelspacing=.18,borderaxespad=.12)
    finish(fig,'counts')

def transfer():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.35,2.46))
    fig.subplots_adjust(left=.067,right=.99,bottom=.19,top=.84,wspace=.42)
    panel(a,'a','Even transverse signal')
    panel(b,'b','Longitudinal error')
    panel(c,'c','Hall error')
    a.set(xlabel=r'$X(B)-X(1\,{\rm T})$  ($\Omega$)',ylabel=r'$Y_{\rm even}$  ($\Omega$)',
          xlim=(-1.3,36),xticks=[0,10,20,30],yticks=[0,-1,-2,-3],ylim=(-3.16,.22))
    for U,col,mark,ls in [(2,blue,'o','-'),(17,red,'s','--')]:
        r=rows('parity_rows',T_K=str(U),variant='0')
        X,E,err=array(r,'X','E','transfer_error')
        a.plot(X-X[0],E-err,ls,lw=1.15,color=col)
        a.scatter(X-X[0],E,s=15,marker=mark,facecolor='white',edgecolor=col,
                  linewidth=.98,zorder=3,label=str(U)+' K')
    a.legend(loc='lower left',fontsize=7.3,handletextpad=.12,labelspacing=.24)
    for ax in (b,c):
        ax.axhspan(-1,1,fc=light,zorder=-3)
        ax.axhline(0,color=gray,lw=.7)
        ax.set(xlim=(2.62,9.37),xticks=[3,5,7,9],xlabel='Withheld field (T)')
    b.set(ylim=(-1.46,3.83),yticks=[-1,0,1,2,3],ylabel=r'Prediction $-$ reading  ($\Omega$)')
    c.set(ylim=(-1.65,8.15),yticks=[-1,1,3,5,7],ylabel=r'Prediction $-$ reading  ($\Omega$)')
    for T,col,mark in [(3,blue,'o'),(20,red,'s')]:
        for journal,U in [(True,17 if T==3 else 2),(False,23-T)]:
            eq=dict(source_K=str(T),target_K=str(U),rule='absolute',f1_T='166',f2_T='795')
            if journal:
                sel=rows('published_rows',variant='0',**eq)
                v='B_T'
            else:
                sel=rows('transfer_rows',extraction='0',train_pairs='2',**eq)
                v='field_T'
            B,x,y=array(sel,v,'err_X','err_Y')
            assert len(B)==6
            for ax,value in ((b,x),(c,y)):
                ax.plot(B,value,marker=mark,ls='-' if journal else ':',mfc=col if journal else 'white',
                      color=col,lw=1.2,ms=3.7,mew=.9,label=(r'$%d\rightarrow %d$ K'%(T,U)))
                assert min(value)>ax.get_ylim()[0] and max(value)<ax.get_ylim()[1]
    c.legend(loc='upper left',fontsize=6.6,handletextpad=.34,borderaxespad=.25,labelspacing=.15)
    finish(fig,'transfer')
if __name__=='__main__':
    counts()
    transfer()
