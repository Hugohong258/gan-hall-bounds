"""Forward checks for both measurement geometries. These numerical tests
are independent of the interval inequalities. A bar uses rho_xx directly.
"""
import csv
import numpy as np
from scipy.optimize import brentq
from certify import base,check,save,D0
from tensor import direct,invariants,construct,B,X,Y
from bar_optimum import FULL,CUT
from window import figdata,obs

def bar_check(p):
    R,z,C,d,h=map(float,p.response())
    q=np.sqrt(z)
    eta=1-d/(z*h)
    j=h/(R*q)
    n=C/(z*R)
    def matrices(K):
        # Solve two ordinary cubics with numpy, without the verification code.
        L=K**.5
        x=np.max(np.roots([1,-j/L,-1-n,eta*j/L]).real)
        y=np.sort(np.roots([1,-j*L,-1-n,eta*j*L]).real)[1]
        s=x*(eta-y*y)/(eta*(x*x-y*y))
        t=y*(x*x-eta)/(eta*(x*x-y*y))
        r=h*eta/(q*x*y)
        a=r/t
        b=r/s
        A=np.array([np.diag([a/L,a*L]),np.diag([b*L,b/L])])
        hall=q*np.array([x*a,y*b])
        return A,hall,np.linalg.det(A.sum(0))/(a*b/r)**2-1
    K=brentq(lambda z:matrices(z)[-1],float(p.lower),float(p.upper),xtol=1.e-15)
    A,H,_=matrices(K)
    check(min(H)>0 and np.max(abs(np.linalg.cond(A)-K))<2.e-14,'bar slopes and conditioning')
    rho,_,hall=direct(A,H,B)
    f=B*B/(1+z*B*B)
    ex=(rho[:,0,0]-X)[p.first:]
    ey=(hall-Y)[p.first:]
    diff=max(np.max(abs(rho[:,0,0]-R-C*f)),np.max(abs(hall-B*(h-d*f))))
    check(diff<1.e-10 and abs(max(abs(ex))-1)<1.e-10 and abs(max(abs(ey))-1)<1.e-10,'bar reconstruction')
    check(np.array_equal(np.where(abs(ex)>1-1.e-8)[0]+p.first,[p.low,p.mid,54])
          and np.array_equal(np.where(abs(ey)>1-1.e-8)[0]+p.first,[p.hall,54]),'five bar contacts')
    save(base/'checked',('bar_points' if p.first==0 else 'bar_cut_points'),['i','B_T','bar_X','bar_Y','res_X','res_Y'],
         [[i,b,rho[i,0,0],hall[i],ex[i-p.first],ey[i-p.first]] for i,b in enumerate(B) if i>=p.first])
    print('Bar principal ratio, maximum forward discrepancy',K,diff)
    return A,H

def general_check():
    rng=np.random.default_rng(542750)
    peak=0
    for _ in range(2500):
        raw=rng.normal(size=(2,2,2))
        A=raw@raw.swapaxes(-1,-2)+np.eye(2)*.7
        # Order by geometric mobility. Separate the values from equality.
        m=np.exp(rng.uniform(-2,1,2))
        m[0]=max(m)*1.25
        m[1]=min(m)*.8
        H=m*np.sqrt(np.linalg.det(A))
        R,h,z,C,d=invariants(A,H)
        q=np.sqrt(z);x,y=m/q
        E=1-d/(z*h)
        a,b=np.sqrt(np.linalg.det(A))
        D=np.sqrt(np.linalg.det(A.sum(0)))
        s,t=a/D,b/D
        j=h/(q*R[0,0]);N=C[0,0]/(z*R[0,0])
        u=A[0,0,0]/a
        v=A[1,0,0]/b
        m1=A[0]/a;m2=A[1]/b
        cross=np.trace(np.linalg.solve(m1,m2))
        values=[(x*x-1-N)*x-j*u*(x*x-E),(y*y-1-N)*y-j*v*(y*y-E),
                s+t-(1+x*y/E)/(x+y),s-t-(1-x*y/E)/(x-y),
                s*s+t*t+s*t*cross-1]
        peak=max(peak,max(abs(np.array(values))))
        check(y*y<E<x*x and y*y<1+N<x*x,'root order')
        for j0 in [0.,1.,7.]:
            f=j0**2/(1+z*j0**2)
            obs=R+f*C
            test=(A[0]*b*b*(1+(m[1]*j0)**2)+A[1]*a*a*(1+(m[0]*j0)**2))/(D*D*(1+z*j0*j0))
            peak=max(peak,np.max(abs(obs-test)))
    check(peak<1.e-8,'rotated bar identities')
    print('2500 rotated pairs, maximum absolute identity error',peak)

def run():
    folder=base/'checked'
    out=[]
    def add(name,A,H):
        for j,(m,h) in enumerate(zip(A,H)):
            out.append([name,j+1,float(D0)/h,1.e4*h/m[0,0],1.e4*h/m[1,1],np.linalg.cond(m)])
    add('CSV_optimal_bar',*bar_check(FULL))
    add('CSV_optimal_cut_bar',*bar_check(CUT))
    general_check()
    rows=list(csv.DictReader((folder/'window_witnesses.csv').read_text(encoding='utf8').splitlines()))
    for v in rows:
        key=v['case']
        if key not in ('CSV_0.50','Fig4_grid','FigS3_grid'):continue
        r,q,c,D,hp,offset=(float(v[k]) for k in ['r','q','kappa_D0','D0','reduced_h','example_slope_added'])
        src={'CSV_0.50':obs,'Fig4_grid':figdata,'FigS3_grid':lambda:figdata(3)}[key]()
        grid=np.array([list(map(float,src[k])) for k in src if k>=int(v['first'])])
        b,x,y=grid.T
        w=(c+np.sqrt(c*c-D*D))/D
        A,h=construct(r,q*q,D*q,hp+offset,w)
        rho,xhat,yhat=direct(A,h,b)
        if key=='FigS3_grid':
            check(np.max(abs(A[:,0,0]-A[:,1,1]))<1.e-10,'3 K isotropic realization')
            xhat=rho[:,0,0]
        f=b*b/(1+(q*b)**2)
        peak=max(np.max(abs(xhat-np.sqrt(r*r+2*r*c*f+(D*f)**2))),
                 np.max(abs(yhat-b*(hp+offset-q*D*f))))
        res=max(np.max(abs(xhat-x)),np.max(abs(yhat-b*offset-y)))
        check(peak<1.e-10 and res<float(v['total_including_pad_upper'])+1.e-10,'window fit')
        print(key,'max residual',res,'matrix discrepancy',peak)
        add(key,A,h)
    save(folder,'geometry_sheets',['case','channel','N_1e13_cm-2','mux_cm2_Vs','muy_cm2_Vs','ratio'],out)
if __name__=='__main__':run()
