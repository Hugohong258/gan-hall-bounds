"""Independent matrix inversion for two anisotropic sheets. Floating-point check.
No empirical error bars are inferred by these tests.
"""
import numpy as np
from scipy.optimize import brentq
from geometry import Problem,R,base,save,B,X,Y,check
from certify import D0
import csv
J=np.array([[0.,-1.],[1.,0.]])
B,X,Y=(np.array(a,float) for a in [B,X,Y])
def direct(A,h,t):
    total=sum(np.linalg.inv(m+v*t[...,None,None]*J) for m,v in zip(A,h))
    rho=np.linalg.inv(total)
    s=(rho+rho.swapaxes(-1,-2))/2
    return rho,np.sqrt(np.linalg.det(s)),(rho[...,1,0]-rho[...,0,1])/2
def invariants(A,h):
    m=A[0]+A[1]; H=sum(h); M=np.linalg.det(m)
    p=np.linalg.solve(m,A[1]); T=H*p-h[1]*np.eye(2)
    r=np.linalg.inv(np.linalg.inv(A[0])+np.linalg.inv(A[1]))
    return (r,h[0]*np.linalg.det(p)+h[1]*np.linalg.det(np.eye(2)-p),
            H*H/M,T.T@m@T/M,H*np.linalg.det(T)/M)
def check_general():
    rng=np.random.default_rng(37043);maxerr=0;maxdet=0
    for j in range(2000):
        m=rng.normal(size=(2,2,2))
        a=m@m.swapaxes(-1,-2)+np.eye(2)*.3
        h=rng.uniform(-2,2,2)
        if j%10==0:h[1]=-h[0]
        t=np.array([-6.,-1.,0.,.4,2.,9.])
        rho=direct(a,h,t)[0]
        r,h0,z,c,d=invariants(a,h)
        f=t**2/(1+z*t**2)
        pred=r+c*f[:,None,None]+((h0-d*f)*t)[:,None,None]*J
        maxerr=max(maxerr,float(np.max(abs(rho-pred)/(1+abs(rho)))))
        maxdet=max(maxdet,abs(d*d-z*np.linalg.det(c))/(1+d*d))
    check(maxerr<1.e-11 and maxdet<1.e-11,'noncoaxial matrix identity')
    print('2000 SPD pairs: maximum scaled residual and determinant mismatch',maxerr,maxdet)
    return [2000,maxerr,maxdet]
def construct(r,z,d,h,w):
    q=z**.5
    W=(d/q)*np.array([w,1/w])
    K=W/(r*z)
    b=h-d/z
    def split(f):
        p=(2*f+K+np.sqrt(K**2+4*K*f*(1-f)))/(2*(1+K))
        H=r*q/np.sqrt(np.prod(p*(1-p)))
        return p,H,H*f*(1-f)-b
    f=brentq(lambda u:split(u)[2],.00001,.99999,xtol=2.e-15)
    p,H,_=split(f)
    return np.array([np.diag(r/p),np.diag(r/(1-p))]),H*np.array([1-f,f])
def table():
    result=[];residual=[];summary=[];balanced=[]
    with (base/'checked/vdp.csv').open() as g: problems=list(csv.DictReader(g))
    for j,row in enumerate(problems):
        problem=Problem(*[R(row[key]) for key in ['eps_X','eps_Y','gain_Y']])
        gamma,z,d,h,_=problem.vdp()
        r=float(problem.r);w=float(gamma.center())**.5
        a,hv=construct(r,*[float(u.center()) for u in (z,d,h)],w)
        rho,x,y=direct(a,hv,B)
        xx=x-X;yy=y-float(problem.gain)*Y
        check(abs(max(abs(xx))-float(problem.dx))<2e-11 and abs(max(abs(yy))-float(problem.dy))<2e-11,'forward residual')
        vh=np.array([[float(D0)/v,v/m[0,0]*1e4,v/m[1,1]*1e4] for m,v in zip(a,hv)])
        r0,_,z2,c,_=invariants(a,hv)
        eig=np.linalg.eigvals(np.linalg.solve(r0,c))
        check(abs(np.max(eig)/np.min(eig)-w*w)<3e-11,'gamma')
        for k,vals in enumerate(vh):
            result.append([j,float(problem.dx),float(problem.dy),float(problem.gain),k+1,*vals])
        # The congruence equalizing the two mobility condition numbers.
        t=(a[0,1,1]*a[1,1,1]/(a[0,0,0]*a[1,0,0]))**.125
        Q=np.diag([t,1/t])
        ab=Q.T@a@Q
        cond=np.linalg.cond(ab)
        from shape import upper
        check(max(abs(cond-float(upper(problem).center())))<2.e-11,'shape identity')
        _,xb,yb=direct(ab,hv,B)
        check(max(abs(xb-x))+max(abs(yb-y))<2.e-11,'balanced solution')
        for k,(v,m) in enumerate(zip(hv,ab)):
            balanced.append([j,float(problem.dx),float(problem.dy),float(problem.gain),k+1,
                             float(D0)/v,v/m[0,0]*1e4,v/m[1,1]*1e4,cond[k]])
        if problem.dx==problem.dy==problem.gain==1:
            print('Balanced',balanced[-2:])
            print('Two sheets in normalized axes [density, mobility x, mobility y]',vh, 'sum',sum(vh[:,0]))
            print('r0, c',r0,c)
            for i,t in enumerate(B):residual.append([i,t,X[i],Y[i],x[i],y[i],xx[i],yy[i],rho[i,0,0],rho[i,1,1]])
            summary.append(['vdp',np.max(abs(xx)),np.max(abs(yy)),np.sqrt(np.mean(np.r_[xx,yy]**2)),*np.diag(c)])
            # Scalar congruence with determinant 1 changes directional mobilities, not the observables.
            Q=np.array([[1.3,.75],[0,1/1.3]])
            _,x2,y2=direct(Q.T@a@Q,hv,B)
            check(max(abs(x2-x))+max(abs(y2-y))<2.e-11,'unimodular invariance')
            # Compare the paired mean from the two recorded fields with the midpoint.
            from certify import Bp,Bm
            t=np.array(Bp+Bm,float);_,x2,y2=direct(a,hv,t)
            print('VDP mean-field vs actual-field pair',np.max(np.abs(x2.reshape(2,-1).mean(0)-x)),np.max(np.abs(y2.reshape(2,-1).mean(0)-y)))
    p=Problem()
    k,z,c,d,h,_=p.directional()
    k,z,c,d,h,r=map(float,[k,z,c,d,h,p.r])
    # Isotropic Hall coefficient is divided by sqrt(k).  Rxx unchanged.
    ai,hi=construct(r,z,d/np.sqrt(k),h/np.sqrt(k),1.)
    a=ai.copy();a[:,1,1]*=k
    hd=hi*np.sqrt(k)
    rho,_,y=direct(a,hd,B)
    xx=rho[:,0,0]-X;yy=y-Y
    check(max(abs(xx))<1+1e-10 and max(abs(yy))<1+1e-10,'directional witness')
    summary.append(['directional',max(abs(xx)),max(abs(yy)),np.sqrt(np.mean(np.r_[xx,yy]**2)),c,c*k])
    for j,(m,h) in enumerate(zip(a,hd)):
        result.append(['bar',1,1,1,j+1,float(D0)/h,h/m[0,0]*1e4,h/m[1,1]*1e4])
    save(base/'checked','balanced',['case','eps_X','eps_Y','gain_Y','channel','N_1e13_cm-2','mux_cm2_Vs','muy_cm2_Vs','condition'],balanced)
    save(base/'checked','tensor_summary',['geometry','max_X','max_Y','RMS_110','Cxx','Cyy'],summary)
    save(base/'checked','tensor_sheets',['case','eps_X','eps_Y','gain_Y','channel','N_1e13_cm-2','mux_cm2_Vs','muy_cm2_Vs'],result)
    save(base/'checked','tensor_points',['i','B_T','data_X','data_Y','vdp_X','vdp_Y','res_X','res_Y','xx','yy'],residual)
if __name__=='__main__':
    table()
    save(base/'checked','tensor_random',['n','scaled_residual','determinant_residual'],[check_general()])
