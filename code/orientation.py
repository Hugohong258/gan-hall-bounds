"""Independent numerical checks of the fixed-direction result.
The extremum argument in the article is analytic. No angle grid is used there.
"""
from pathlib import Path
import numpy as np
import csv
out=Path(__file__).resolve().parent/'checked'
def check(test,reason):
    if not test:raise ArithmeticError(reason)
def vectors(angles):
    return np.stack([np.cos(angles),np.sin(angles)],axis=-1)
def geometry(theta,psi,K):
    U=vectors(theta-psi[:,None])
    U[:,:,0]*=np.sqrt(K[:,None])
    r=(U**2).sum(axis=2)
    U/=np.sqrt(r)[:,:,None]
    sin=U[:,:,0]*np.roll(U[:,:,1],1,axis=1)-U[:,:,1]*np.roll(U[:,:,0],1,axis=1)
    a=abs(sin*np.roll(sin,-1,axis=1))
    # Compute the range for all three choices in which the projected
    # coordinates of the two opposite vertices of the doubled angles agree.
    phi=np.arctan2(U[:,:,1],U[:,:,0])
    poles=(phi.sum(axis=1)[:,None]-phi)/2
    values=np.cos(phi[:,None,:]-poles[:,:,None])**2
    ranges=np.ptp(values,axis=-1)
    check(np.max(abs(ranges-a))<5.e-14,'altitudes')
    return r,np.min(ranges,axis=1)
def run():
    rng=np.random.default_rng(998631)
    N=20000;K=10**rng.uniform(0,3,N)
    theta=np.broadcast_to(np.arange(3)*np.pi/3,(N,3))
    phi=rng.uniform(0,np.pi,N)
    r,g=geometry(theta,phi,K)
    ratio=3*K/(4*np.sqrt(np.prod(r,axis=1)*np.max(r,axis=1)))
    check(np.max(abs(g-ratio))<3e-13,'equally spaced triangle')
    check(np.min(g-3/(K+3))>-1e-13,'lower guarantee')
    _,aligned=geometry(theta,np.zeros(N),K)
    check(np.max(abs(aligned-3/(K+3)))<1e-13,'realizing angle')
    # Rotate the vertex between the two smallest angular gaps to zero.
    gaps=np.sort(rng.dirichlet([1.,1.,1.],N),axis=1)*np.pi
    arr=np.stack([-gaps[:,0],np.zeros(N),gaps[:,1]],axis=1)
    _,test=geometry(arr,np.zeros(N),K)
    check(np.max(test-3/(K+3))<1.e-13,'upper bound for every competing triple')
    # Fit zero-field tensors from noisy directional values, then check
    # explicit perturbations attaining the spectral norm error bound.
    t=theta[0];S=np.stack([np.cos(t)**2,np.sin(2*t),np.sin(t)**2],axis=1)
    errors=np.vstack((rng.uniform(-1,1,(N,3)),np.array([[1,-1,1.]])))
    a,b,c=(np.linalg.inv(S)@errors.T)
    norm=abs((a+c)/2)+np.hypot((a-c)/2,b)
    check(np.max(norm)<=5./3+2e-14 and abs(norm[-1]-5./3)<2e-14,'metric error')
    out.mkdir(exist_ok=True)
    with (out/'orientation.csv').open('w',encoding='utf8',newline='') as f:
        tab=csv.writer(f);tab.writerow('seed trials min_K max_K equal_error aligned_error competitor_excess max_metric_error'.split())
        tab.writerow([998631,N,min(K),max(K),max(abs(g-ratio)),max(abs(aligned-3/(K+3))),max(test-3/(K+3)),max(norm)])
    print(N,'sets checked, equal-angle and aligned errors',max(abs(g-ratio)),max(abs(aligned-3/(K+3))))
if __name__=='__main__':run()
