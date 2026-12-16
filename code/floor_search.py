"""Optional generation of an active-set candidate for the two-sheet residual.
The proof itself is independent of the convergence of these numerical solvers.
"""
from geometry import Problem,B,X,Y,R,check,base
import mpmath as mp
import numpy as np
from scipy.optimize import minimize
from tensor import construct,direct
from certify import D0,save
import csv
def solve():
    t,x,y=[np.array(u,float) for u in [B,X,Y]]
    p=Problem(R('.4'),R('.4'))
    z=p.root().center();d,h=p.common(z)
    k=(p.A-p.H2(z))/(2*p.r*p.F(p.a,z))
    init=np.array([p.r,k,h,d,z,R('.4')],float)
    def constraints(v):
        r,k,h,d,z,e=v
        f=t*t/(1+z*t*t)
        return e-np.abs(np.r_[np.sqrt(r*r+2*r*k*f+d*d*f*f/z)-x,t*(h-d*f)-y])
    a=minimize(lambda v:v[-1],init,method='SLSQP',bounds=[(335,342),(.4,2),(23.,29.),(.02,.18),(.004,.025),(.001,2)],
               constraints={'type':'ineq','fun':constraints},options={'ftol':1.e-12,'maxiter':1400,'eps':1.e-10})
    print('Numerically active scalar indices (X then Y)',np.flatnonzero(constraints(a.x)<1.e-6))
    mp.mp.dps=55
    def convert(g):return mp.mpf(g.numerator)/g.denominator
    t,x,y=[[convert(v) for v in u] for u in (B,X,Y)]
    def eq(r,k,h,d,z,e):
        f=[a*a/(1+a*a*z) for a in t]
        return [mp.sqrt(r*r+2*r*k*f[i]+d*d*f[i]*f[i]/z)-x[i]-s*e for i,s in [(0,1),(22,-1),(49,1),(54,-1)]]+[
            t[i]*(h-d*f[i])-y[i]-s*e for i,s in [(34,-1),(54,1)]]
    met=mp.findroot(eq,tuple(map(float,a.x)))
    print('Polished (r, kappa D0, h, d, z, tolerance)',*[mp.nstr(u,24) for u in met])
    check(abs(met[5]-mp.mpf('.113491924702894738'))<mp.mpf('1e-16'),'active-set recovery')
def forward():
    folder=base/'checked'
    with (folder/'tensor_floor.csv').open(encoding='ascii') as f:rows=list(csv.DictReader(f))
    t,x,y=[np.array(a,float) for a in [B,X,Y]];pts=[];par=[]
    for row in rows:
        r,z,h,d=map(float,[row[k] for k in ['r','z','h','d']])
        kk=float(row['kappa_D0'])*np.sqrt(z)/d
        w=kk+np.sqrt(kk**2-1)
        a,hs=construct(r,z,d,h,w)
        b=(a[0,1,1]*a[1,1,1]/(a[0,0,0]*a[1,0,0]))**.125
        Q=np.diag([b,1/b]);ab=Q.T@a@Q
        for j,(v,m) in enumerate(zip(hs,ab)):
            par.append([row['case'],j+1,float(D0)/v,1.e4*v/m[0,0],1.e4*v/m[1,1],float(np.linalg.cond(m))])
        _,xx,yy=direct(ab,hs,t)
        check(max(abs(xx-x))<float(row['error_upper'])+2.e-11 and max(abs(yy-y))<float(row['error_upper'])+2.e-11,'direct fit')
        pts.extend([row['case'],j,t[j],xx[j],yy[j],xx[j]-x[j],yy[j]-y[j]] for j in range(len(t)))
    save(folder,'floor_points','case i B_T Xhat Yhat res_X res_Y'.split(),pts)
    save(folder,'floor_sheets','case channel N_1e13_cm-2 mux_cm2_Vs muy_cm2_Vs condition'.split(),par)
if __name__=='__main__':solve();forward()
