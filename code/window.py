"""Three nonzero fields, unknown linear Hall subtraction, and a bar bound.

The observation boxes are assumptions. All proof comparisons use fractions.
The optimizer is absent from the verification path. For the figure the model
targets are the reduced ordinates W, with no estimate of the removed slope.
"""
from certify import base,B,X,Y,Bp,Bm,check,save,outward,R
from geometry import interval,Problem
import csv

def root(x,upper=False):
    return interval(x).sqrt()[int(upper)]

def figdata(temp=2):
    rows=list(csv.DictReader((base/f'plot_{temp}K.csv').read_text(encoding='utf8').splitlines()))
    check([int(t['pair']) for t in rows]==list(range(27,55) if temp==2 else range(2,10)),'retained indices')
    check(all(abs(R(t['B_grid_T'])-R(t['B_read_T']))<R('.001') for t in rows),'field grid')
    return {int(t['pair']):tuple(R(t[k]) for k in ['B_grid_T','X_ohm','W_ohm']) for t in rows}

def obs():
    return dict(enumerate(zip(B,X,Y)))

def bound(data,low,mid,top,eps,db):
    """All s values are computed from squared fields. s_+ uses l-,a+,c-.
    For z above z0, freeze the increasing denominator 1+l_-^2 z at z0.
    The resulting majorant of H^2 is convex in z. No sampling of z is used.
    """
    lo,xl,_=data[low]; a,xa,ya=data[mid]; c,xc,yc=data[top]
    check(lo>=db>=0 and lo+db<a-db and a+db<c-db,'field bands')
    check(xl>eps>0 and xl+2*eps<xa and xa+2*eps<xc,'X order')
    def slopes(v,b):
        return [(v+u*eps)/(b+w*db) for u in (-1,1) for w in (-1,1)]
    dmax=max(slopes(ya,a))-min(slopes(yc,c))
    dmin=min(slopes(ya,a))-max(slopes(yc,c))
    check(0<dmin<dmax,'Hall drop must stay positive')
    r=xl+eps
    L=(xa-eps)**2-r*r
    U=(xc+eps)**2-r*r
    smax=(xa-xl+2*eps)/(xc-xl)
    phi=(xa-xl-2*eps)/(xc-xl)
    b0,b1=(lo-db)**2,(lo+db)**2
    a0,a1=(a-db)**2,(a+db)**2
    c0,c1=(c-db)**2,(c+db)**2
    def s(z,b=b0,t=a1,v=c0):
        return (t-b)*(1+v*z)/((v-b)*(1+t*z))
    def zfor(ratio,b=b0,t=a1,v=c0):
        k=(t-b)/(v-b)
        check(k<ratio and k*v>ratio*t,'finite positive z cutoff')
        return (ratio-k)/(k*v-ratio*t)
    def S(z):return s(z)/(1-s(z))
    def gap(z):return s(z)*U-L-dmax*dmax*S(z)/z
    def G(z):return S(z)*(s(z)*U-L)
    zlo=zfor(L/U)
    zmax=zfor(smax,b1,a0,c1)
    check(0<zlo<zmax and gap(zlo)<0<gap(zmax),'q bracket')
    left,right=zlo,zmax
    for _ in range(96):
        t=(left+right)/2
        if gap(t)<0:left=t
        else:right=t
    check(gap(left)<=0<=gap(right),'root bracket')
    def cap(z):
        coef=dmax*(a1-b0)/(c0-a1)/(1+b0*z)
        return max(coef**2*(1+c0*t)**2/t for t in [z,zmax])
    p2=max(G(right),cap(right))
    check(0<p2<L and (L-p2)**2>4*r*r*p2,'nontrivial bound')
    p=root(p2,True)
    k=(L-p2)/(2*r*p)
    gamma=(k+root(k*k-1))**2
    spread=root((L-p2)**2-4*r*r*p2)/(r*r*smax)
    # C + q^2 R0 and R(l) are positive linear combinations of A1,A2.
    # The generalized condition number of the pair is at most A^2.
    beta=(c1-b0)*zmax/(1+c1*zmax)
    check(0<beta<1 and k>1 and gamma>1 and spread>0,'shape signs')
    ratio=root(1+1/(beta/spread+1/(gamma-1)))
    out={'first':low,'mid':mid,'last':top,'eps_ohm':eps,'dB_T':db,
         'D_min':outward(dmin),'D_max':outward(dmax,True),
         'z_max':outward(zmax,True),'split_q_hi':outward(root(right,True),True),
         'P_upper':outward(p,True),'kappa_lower':outward(k),
         'Gamma_lower':outward(gamma),'spread_pp_lower':outward(100*spread),
         'A_sheet_lower_coarse':outward(ratio)}
    if db==0:
        # A separate test if the longitudinal column is a fixed direction.
        # A lower bound on the ratio s follows from the measured increments.
        zbar=zfor(phi)
        check(zlo<zbar<zmax,'directional z interval')
        K2=cap(zbar)/(xa-xl-2*eps)**2
        tau=beta*r/(xc-xl-2*eps)
        check(0<K2<1 and tau>0,'directional shape')
        # K^2 >= (1+tau)/A - tau*A. The right side decreases in A>=1
        # and tau>=0, so the following outward-rounded root is necessary.
        abar=2*(1+tau)/(K2+root(K2**2+4*tau*(1+tau),True))
        check((1+tau)/abar-tau*abar>=K2 and abar>1,'bar lower bound')
        out.update(K2_upper=outward(K2,True),tau_upper=outward(tau,True),
                   A_bar_lower_coarse=outward(abar),A_either_lower_coarse=outward(min(abar,ratio)))
        if low==0:
            exact,z,cm,d,h,_=Problem().directional()
            check(K2==exact and z==zbar and d/z<h,'sharp full-grid K2')
            check(cm>0 and d>0 and K2>R('.91'),'bar construction')
    else:out.update(K2_upper='',tau_upper='',A_bar_lower_coarse='',A_either_lower_coarse='')
    return out

def witness(data,low,values,padding,field_error):
    """Rigorous bounds over every nominal ordinate and field interval.

    For fixed b>0, F is increasing. A nonnegative cone coefficient makes X
    increasing. W=b(h'-q D0 F) is bounded by the four endpoint products.
    padding allows the measured ordinate to move as well. A linear Hall
    slope can be restored for the existence example by the chosen addend.
    """
    r,q,C,D,hp,add=map(R,values)
    check(q>0 and C>=D>0 and r>0 and hp+add-D/q>0,'two-hole extension')
    ex=ey=R(0)
    for j,(b,x,w) in data.items():
        if j<low:continue
        bounds=[b-field_error,b+field_error]
        check(min(bounds)>0,'positive fields')
        fs=[t*t/(1+(q*t)**2) for t in bounds]
        for f in fs:
            u=r*r+2*r*C*f+(D*f)**2
            ex=max(ex,x-root(u),root(u,True)-x)
            for t in bounds:ey=max(ey,abs(t*(hp-q*D*f)-w))
    check(max(ex,ey)+padding<1,'all-field two-hole example')
    return [low,len([j for j in data if j>=low]),*values,padding,field_error,
            outward(ex,True),outward(ey,True),outward(max(ex,ey)+padding,True)]

def run():
    folder=base/'checked';folder.mkdir(exist_ok=True)
    source=obs();fig=figdata()
    check([i for i in range(len(B)) if min(Bp[i],Bm[i])>=R('.5')]==list(range(26,55)),
          '29 pairs above weak-localization cutoff')
    tests=[('CSV_full',source,0,44,'1','0'),
           ('CSV_0.50',source,26,45,'1','0'),
           ('CSV_0.55',source,27,45,'1','0'),
           ('Fig4_grid',fig,27,44,'1','0'),
           ('Fig4_expanded',fig,27,44,'1.1','.002'),
           ('Fig4_stress',fig,27,44,'1.2','.005')]
    res=[{'case':name,**bound(src,i,j,54,R(e),R(t))} for name,src,i,j,e,t in tests]
    for row in res:
        print(row['case'],*[row[k] for k in ('Gamma_lower','spread_pp_lower','A_sheet_lower_coarse','A_bar_lower_coarse')])
    check(R(res[0]['A_bar_lower_coarse'])>R('1.0102'),'bar full grid')
    check(R(res[4]['spread_pp_lower'])>R('10'),'slope-free extraction')
    save(folder,'windows',list(res[0]),[list(t.values()) for t in res])
    # C=kappa*D0. Restored slopes serve only to demonstrate existence.
    vals1=['338.948','.09986','1.17121','.87158','26.15616','0']
    vals2=['332.734','.099375','1.27134','.90164','-.10477','26.79']
    vals3=['192.395','.12092','.93908','.93908','-.03470','18.62']
    check(vals3[2]==vals3[3],'isotropic example for the 3 K Hall bar')
    witnesses=[['CSV_0.50',*witness(source,26,vals1,R(0),R(0))],
               ['Fig4_grid',*witness(fig,27,vals2,R(0),R(0))],
               ['Fig4_expanded',*witness(fig,27,vals2,R('.1'),R('.002'))],
               ['Fig4_stress',*witness(fig,27,vals2,R('.2'),R('.005'))],
               ['FigS3_grid',*witness(figdata(3),2,vals3,R(0),R(0))],
               ['FigS3_expanded',*witness(figdata(3),2,vals3,R('.1'),R('.002'))]]
    save(folder,'window_witnesses',
         ['case','first','n','r','q','kappa_D0','D0','reduced_h','example_slope_added',
          'ordinate_pad','dB_T','X_error_upper','Y_error_upper','total_including_pad_upper'],witnesses)
    for row in witnesses:print('witness',row[0],row[-1])

if __name__=='__main__':run()
