"""A field-dependent scalar alternative with fixed orbital counts.
Two witnesses are bounded by interval arithmetic at all eight plotted pairs.
No particular dependence on B is imposed for the necessary ratio bound.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from density import CONV, read, save, numbers, need, dec
from bar_direction import CASES, round_bound

def ratio_bound(vals):
    l,u,m,n,ex,ey,db,dg,ds=numbers(vals)
    B,X,Y=read(3)
    U=(Y[1]-ey/(1-dg))/(B[1]+db)
    V=(Y[-1]+ey/(1-dg))/(B[-1]-db)
    L=(1-ds)*X[-1]-ex
    y=(1+dg)*Y[-1]+ey
    omega=l*n/(l+n)**2
    H_max=CONV*(1/l+1/m)/(1-dg)
    b_min=CONV/((u+n)*(1+dg))
    k=4*omega*(1+(L/y)**2)
    need(k>1 and U>CONV/(m*(1-dg))>V>b_min,'scalar bound hypotheses')
    # p1(B) is the zero-Lorentz conductance share at B.
    # Bound p1(1.8)-p1(9) below, and therefore its odds ratio.
    c1=(U-b_min)/H_max
    c2=k/(k-1)*(V-b_min)/H_max
    need(c1>c2>0,'positive separation')
    scale=10**15
    a=isqrt(int(c1*scale**2));b=isqrt(int(c2*scale**2))+1
    need(Q(a*a,scale**2)<=c1 and Q(b*b,scale**2)>=c2,'outward square roots')
    diff=Q(a-b,scale)
    odds=((1+diff)/(1-diff))**2
    return U,V,k,diff,odds,100*(1-1/odds)

def enclose(par,l,r,f1,f2):
    """Scalar Drude conductances in the rectangle of fields [l,r]."""
    a,d,s,t=par
    need(0<l<=r and min(a,d)>0 and s>=0 and t<=0 and 1+t*(r/9)**2>0,'positive field and parameters')
    yl=xl=xu=yu=Q(0)
    for f,lo,hi in [(f1,a/(1+s*(r/9)**2),a/(1+s*(l/9)**2)),
                    (f2,d/(1+t*(l/9)**2),d/(1+t*(r/9)**2))]:
        q0=lo*f/CONV/(1+(r*hi)**2)
        q1=hi*f/CONV/(1+(l*lo)**2)
        xl+=q0;xu+=q1;yl+=q0*l*lo;yu+=q1*r*hi
    f0=xl*xl+yl*yl;f1=xu*xu+yu*yu
    return xu/f0,xl/f1,yu/f0,yl/f1

def fit_checks():
    B,X,Y=read(3)
    results=[];traces=[]
    for tag,values,f1,f2 in [
       ('scalar3','.16076608 .05077908 .4346727 0',166,795),
       ('scalar4','.16654782 .04992142 .5219871 -.0262507',166,795),
       ('upper4','.16715930 .04786117 .4339888 -.0208806',168,819)]:
        par=numbers(values)
        a,d,s,t=par
        xdev=ydev=xadv=yadv=Q(0)
        for f,x,y in zip(B,X,Y):
            xp,xlo,yp,ylo=enclose(par,f,f,f1,f2)
            need(xp==xlo and yp==ylo,'degenerate interval')
            xdev=max(xdev,abs(xp-x))
            ydev=max(ydev,abs(yp-y))
            u=a/(1+s*(f/9)**2)
            v=d/(1+t*(f/9)**2)
            # Independent complex response using exact scalar rational parts.
            h,k=CONV/f1,CONV/f2
            A,C=h/u,k/v
            need((A+C)*xp-f*(h+k)*yp==A*C-h*k*f*f and
                 (A+C)*yp+f*(h+k)*xp==f*(A*k+C*h),'complex substitution')
            traces.append([tag,dec(f,2),dec(u*10000,5),dec(v*10000,5),
                           dec(xp),dec(yp),dec(xp-x),dec(yp-y)])
            cells=64
            for j in range(cells):
                l=f-Q('.02')+Q('.04')*j/cells
                hi,lo,hy,ly=enclose(par,l,l+Q('.04')/cells,f1,f2)
                xadv=max(xadv,abs(hi-x),abs(lo-x))
                yadv=max(yadv,abs(hy-y),abs(ly-y))
        need(max(xdev,ydev)<Q('.879'),'nominal scalar witness')
        if tag!='scalar3':
            need(xadv+Q('.10')<1 and yadv+Q('.20')<1,'adverse coordinate moves')
        drop=100*s/(1+s)
        results.append([tag,f1,f2,dec(a*10000,5),dec(d*10000,5),dec(s,7),dec(t,7),dec(drop,5)]+
                       [round_bound(v,8,True) for v in
                        (xdev,ydev,xadv+Q('.10'),yadv+Q('.20'))])
    save('bar_scalar','model f1_T f2_T mu1_zero mu2_zero alpha beta fall1_percent peak_X peak_Y '
         'adverse_X_ohm adverse_Y_ohm',results)
    save('bar_scalar_rows','model B_T mu1_cm2Vs mu2_cm2Vs X Y err_X err_Y',traces)

def main():
    out=[]
    for name,vals,_ in CASES[:5]:
        values=ratio_bound(vals)
        if name=='expanded':
            need(values[4]>Q('1.1719') and values[5]>Q('14.6'),'relative fall')
        if name=='calibration':
            need(values[5]>Q('8.4'),'gain stress')
        U,V,k,*low=values
        out.append([name,round_bound(U),round_bound(V,8,True),
                    round_bound(k)]+[round_bound(v) for v in low])
    save('bar_mobility_ratio','case U_lower V_upper k_lower share_gap_lower '
         'ratio_factor_lower relative_fall_percent_lower',out)
    fit_checks()
    print('Scalar alternative and required relative mobility variation passed.')

if __name__=='__main__':
    main()
