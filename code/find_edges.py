"""Discover candidate signed inequalities by equal residuals, plus a
small slack in the favorable direction. All units here are SI unless
the printed label says otherwise. See mobility.py for independent checks.
"""
import mpmath as mp
from refine import B,X,Y,M,s,numbers,base
from functools import lru_cache
import json
mp.mp.dps=60
d=list(X)+list(Y)
def v(f,l,u,q,i):
    k=1+(f*q)**2
    if u is None:
        return (q-l)*f*f/k if i<55 else f*(1+l*q*f*f)/k
    return 1+(q-l)*(u-q)*f*f/k if i<55 else f*(l+u-q+q*l*u*f*f)/k
def column(idx,l,u,q):
    return mp.matrix([v(B[i%55],l,u,q,i) for i in idx])
def derivative(idx,l,u,q):
    return mp.matrix([mp.diff(lambda z:v(B[i%55],l,u,z,i),q) for i in idx])
def weight(idx,l,u,q,p,sgn):
    # An annihilator of both fitted columns and both tangents.
    rows=[column(idx,l,u,q),column(idx,l,u,p),derivative(idx,l,u,q),derivative(idx,l,u,p)]
    mat=mp.matrix([list(t) for t in rows]+[sgn])
    return mp.lu_solve(mat,mp.matrix([0,0,0,0,1]))
def roots_fixed(idx,sgn,l,u,y0):
    def residuals(q,p,w,t,e):
        return list(w*column(idx,l,u,q)+t*column(idx,l,u,p)-mp.matrix([d[i]+sn*e for i,sn in zip(idx,sgn)]))
    q,p,w,t,e=mp.findroot(residuals,y0,tol=mp.mpf('1e-45'),maxsteps=55)
    lam=weight(idx,l,u,q,p,sgn)
    return q,p,w,t,e,lam
def fast(e):
    idx=[0,45,54,99,109];sgn=[1,-1,1,1,-1]
    def eq(q,p,w,t,u):
        return list(w*column(idx,0,u,q)+t*column(idx,0,u,p)-mp.matrix([d[i]+k*e for i,k in zip(idx,sgn)]))
    q,p,w,t,u=mp.findroot(eq,(.003186,.090255,116.63,223.22,.138085),tol=M('1e-49'))
    lam=weight(idx,0,u,q,p,sgn)
    print('fast',s(e),s(u*10000),numbers(lam))
    # Strictly positive L for primal, permitting a tiny perturbation.
    return dict(l='0' if e>=1 else '1e-16',u=s(u),q=numbers([q,p]),v=numbers([w,t]),i=idx,lam=numbers(lam))
def slow(e):
    idx=[34,47,96,97,109];sgn=[1,-1,1,1,-1]
    def intercept(l):
        return mp.matrix([M(1) if i<55 else l*B[i%55] for i in idx])
    def eq(q,p,w,t,r,l):
        a=w*column(idx,l,None,q)+t*column(idx,l,None,p)+r*intercept(l)-mp.matrix([d[i]+k*e for i,k in zip(idx,sgn)])
        C=mp.matrix([list(t) for t in [intercept(l),column(idx,l,None,q),column(idx,l,None,p),
             derivative(idx,l,None,q),derivative(idx,l,None,p)]])
        return list(a)+[mp.det(C)]
    q,p,w,t,r,l=mp.findroot(eq,(.081247,.44395,25.108,1.232,339.66,.026896),tol=M('1e-48'))
    lam=weight(idx,l,None,q,p,sgn)
    print('slow',s(e),s(l*10000),numbers(lam))
    return dict(l=s(l),u=None,r=s(r),q=numbers([q,p]),v=numbers([w,t]),i=idx,lam=numbers(lam))
def ratiofit(e):
    idx=[0,45,54,98,109];sgn=[1,-1,1,1,-1]
    def eq(q,p,w,t,l,u):
        a=w*column(idx,l,u,q)+t*column(idx,l,u,p)-mp.matrix([d[i]+k*e for i,k in zip(idx,sgn)])
        # Stationarity with respect to overall rescaling of [l,u].
        scale=mp.matrix([mp.diff(lambda h:w*v(B[i%55],l*h,u*h,q,i)+t*v(B[i%55],l*h,u*h,p,i),1) for i in idx])
        C=mp.matrix([list(t) for t in [column(idx,l,u,q),column(idx,l,u,p),
             derivative(idx,l,u,q),derivative(idx,l,u,p),scale]])
        return list(a)+[mp.det(C)]
    q,p,w,t,l,u=mp.findroot(eq,(.062506,.117237,149.384,190.465,.02359457,.1474958),tol=M('1e-48'))
    lam=weight(idx,l,u,q,p,sgn)
    print('ratio',s(e),s(u/l),s(l*10000),s(u*10000),numbers(lam))
    return dict(l=s(l),u=s(u),q=numbers([q,p]),v=numbers([w,t]),i=idx,lam=numbers(lam))
if __name__=='__main__':
    for fn in (fast,slow,ratiofit):fn(M(1))
