"""No range, rate or grid approximation in the minimum common tensor error.
A second, independent calculation distinguishes two anisotropy objectives at
0.35 ohm. Uses decimal observations as exact rationals throughout.
"""
from geometry import R,interval,I,Problem,B,X,Y,check,base,outward,save
from certify import plus,mult,power,positive_interval
from math import prod
def scale(a,x):return [v*x for v in a]
def sub(a,b):return plus(a,scale(b,-1))
def der(a):return [v*i for i,v in enumerate(a) if i]
def circ(T,sig,eps):
    # Second divided difference in F_i = B_i^2/(1+B_i^2 z).
    row=[0];a=[1]
    for j,i in enumerate(T):
        t=B[i]**2
        den=prod(t-B[k]**2 for k in T if k!=i)
        a=mult(a,[1,t])
        row=plus(row,scale([1,t],(X[i]+sig[j]*eps)**2/den))
    return mult(a,row)
def measures(r,k,h,d,z):
    # k is kappa*D0 in Eq. (5). The signs and realization are checked here.
    r,k,h,d,z=map(interval,(r,k,h,d,z))
    q=z.sqrt();kk=k*q/d
    check(min(r.lo,q.lo,d.lo,(h-d/z).lo)>0 and kk.lo>1,'two-hole realization')
    gam=(kk+(kk**2-1).sqrt())**2
    v=r*q;delta=d/z;M=(kk-1)*delta;W=(h-v)**2/(2*v)
    s=(M*(W+M+2*delta)/((M+2*delta)*(W+2*h+M))).sqrt()
    check(s.hi<1,'anisotropy')
    return gam,(1+s)/(1-s)
def floor():
    e=R('.11349192')
    p=Problem(e,e)
    zL=p.z(p.A/p.C);zH=p.zmax
    split=R('.01009376040326127')
    check(0<zL<split<zH and X[44]-X[0]>2*e and X[54]-X[44]>2*e,'domain')
    U=circ([0,22,49],[1,-1,1],e)
    L=circ([22,49,54],[-1,1,-1],e)
    u,v=B[34],B[54]
    hlow=(Y[34]-e)/u-(Y[54]+e)/v
    check(hlow>0,'Hall sign')
    dlow=scale(mult([1,u*u],[1,v*v]),hlow/(v*v-u*u))
    # d^2/z <= U(z) and L(z) <= U(z) are both necessary.
    left=sub(power(dlow,2),mult([0,1],U))
    right=sub(L,U)
    margin=R('1e-12')
    left[0]-=margin;right[0]-=margin
    P=positive_interval(left,zL,split)
    Q=positive_interval(right,split,zH)
    # Explicit rational upper example. Coefficients were found by solving
    # the six binding equations, then rounded and rechecked at every field.
    r,k,h,d,z=map(R,['338.961809030881744738','1.178174297372579082',
                    '26.125145569635616655','0.086360044922458306696','0.010093760403261270228'])
    gt,at=measures(r,k,h,d,z)
    cap=R('.11349193');err=R(0)
    for i,t in enumerate(B):
        f=t*t/(1+z*t*t)
        xx=r*r+2*r*k*f+(d*f)**2/z
        yy=t*(h-d*f)
        check((X[i]-cap)**2<xx<(X[i]+cap)**2 and abs(yy-Y[i])<cap,'upper example')
        zz=interval(xx).sqrt()
        err=max(err,abs(zz.lo-X[i]),abs(zz.hi-X[i]),abs(yy-Y[i]))
    check(e<err<cap,'bracket')
    print('minimum common error',outward(e),outward(err,True),'leaves',P,Q)
    return ['floor',outward(e),outward(err,True),r,k,h,d,z,gt,at]
def convex_hall(p,v):
    # H(z)^2 = const * N(z)/D(z) for Hall pair v and sheet pair p.
    N=power(mult([1,v.a*v.a],[1,v.b*v.b]),2)
    D=mult([0,1],power([1,p.a*p.a],2))
    f=sub(mult(der(N),D),mult(N,der(D)))
    second=sub(mult(der(f),D),scale(mult(f,der(D)),2))
    return positive_interval(second,p.z(p.A/p.C),p.zmax)
def distinct_objectives():
    e=R('.35');p=Problem(e,e,mid=43);v=Problem(e,e)
    r=p.r
    lowB=(Y[44]-e)/v.a-v.D*(1/p.z(p.A/p.C)+v.b**2)/(v.b**2-v.a**2)
    check(lowB>0 and min(X[43]-X[0],X[54]-X[43])>2*e,'sign and ordering')
    def p2(z):
        return (p.F(p.a,z)*v.common(z)[0])**2/z
    def x2(z,t):
        x=p.F(t,z)/p.F(p.a,z);pp=p2(z)
        return r*r+(p.A-pp)*x+pp*x*x
    vals=[]
    for j,sign,l,h0 in [(54,1,'0.009033','0.009034'),(44,-1,'0.009090','0.009091')]:
        def gap(z):return x2(z,B[j])-(X[j]+sign*e)**2
        low,high=R(l),R(h0)
        check(gap(low)*gap(high)<0,'root bracket')
        for _ in range(106):
            mid=(low+high)/2
            if gap(mid)*gap(low)>0:low=mid
            else:high=mid
        check(gap(low)*gap(high)<=0,'continuity')
        z=I(low,high)
        d,h=v.common(z)
        k=(p.A-p2(z))/(2*r*p.F(p.a,z))
        gam,cond=measures(r,k,h,d,z)
        for i,t in enumerate(B):
            if i not in [0,43,j]:
                x=x2(z,t)
                check((X[i]-e)**2<x.lo<=x.hi<(X[i]+e)**2,'slack of sheet')
            if i not in [44,54]:
                y=t*(h-d*p.F(t,z))
                check(Y[i]-e<y.lo<=y.hi<Y[i]+e,'slack of Hall')
        if j==54:
            P=convex_hall(p,v)
            check(p.z(p.A/p.C)<z.lo<z.hi<p.zmax,'domain')
            check(p2(p.zmax)<p2(z).lo,'strict endpoint')
            print('convex Hall bound leaves',P)
        print('index',j,'Gamma',float(gam.lo),'A',float(cond.lo))
        vals.append(['sheet_'+str(j),'.35','.35',r,k.center(),h.center(),d.center(),z.center(),gam,cond])
    check(vals[0][-2].hi<vals[1][-2].lo and vals[0][-1].lo>vals[1][-1].hi,'two objectives')
    return vals
def run():
    folder=base/'checked';folder.mkdir(exist_ok=True)
    a=[floor(),*distinct_objectives()]
    out=[]
    for *row,gam,cond in a:
        out.append([*row,outward(gam.lo,False,11),outward(gam.hi,True,11),outward(cond.lo,False,11),outward(cond.hi,True,11)])
    save(folder,'tensor_floor','case error_lower error_upper r kappa_D0 h d z gamma_lower gamma_upper cond_lower cond_upper'.split(),out)
if __name__=='__main__':run()
