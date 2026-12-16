"""Paired within-trace predictions at fixed orbital counts.
Frequency pairs are external inputs and are never refitted. Model families
were selected after looking at the traces. These are sensitivity diagnostics.
"""
import csv
import numpy as np
from scipy.optimize import least_squares
from density import CONV, read, need, OUT, save

def scalar(args,x):
    m,n=args[:2]
    a=args[2] if len(args)>=3 else 0.
    d=args[3] if len(args)>=4 else 0.
    return .1*m/(1+a*x),.1*n/(1+d*x)

def predict(B,params,frequencies,model):
    if model!='free4':
        h1,h2=float(CONV)/np.array(frequencies)
    if model=='tensor4':
        b=h1*h2/(h1+h2)
        R,C,delta,z=params
        return np.array([R+C*B**2/(1+z*B**2),B*(b+delta/(1+z*B**2))])
    if model=='free4':
        n1,n2,m,v=params
        h1,h2=1/(1.602176634e-2*np.array([n1,n2]))
        params=(m,v)
    u,v=scalar(params,(B/9)**2)
    W=1/(u/h1/(1+1j*B*u)+v/h2/(1+1j*B*v))
    return np.array([W.real,W.imag])

def physical(params,frequencies):
    h1,h2=float(CONV)/np.array(frequencies)
    R,C,delta,z=params
    t=h2/(h1+h2)
    k=C/(z*R)
    a=(2*t+k+np.sqrt(k*k+4*k*t*(1-t)))/(2*(1+k))
    w=t+delta/((h1+h2)*(a-t))
    return t<a<1 and t<w<1

def starts(model):
    if model=='tensor4':
        return [50,.01,.01,.0001],[400,8,30,1.],[
            [190,1.6,5.,.03],[210,1.2,4.,.02],[170,2.4,8.,.06]]
    if model=='free4':
        return [.001,.001,.01,.01],[20,20,8,8],[
            [.7,4.,1.8,.4],[1.,3.5,1.3,.5],[.3,3.,2.3,.3]]
    k=int(model[-1])
    return [.01,.01,-.6,-.6][:k],[8,8,2,2][:k],[
        v[:k] for v in ([1.8,.4,0,0],[1.2,.5,.3,.1],[.3,1.,.6,-.1])]

def main():
    OUT.mkdir(exist_ok=True)
    summary=[];fits=[];predictions=[]
    for T in [3,20]:
        data=np.array(read(T),dtype=float)
        B=data[0];obs=data[1:]
        for f in [(166,795),(168,819)]:
            for model in ['fixed2','tensor4','scalar3','scalar4','free4']:
                lo,hi,init=starts(model)
                def calc(p):
                    return predict(B,p,f,model)
                for method,masks in [('pairs',np.eye(8,dtype=bool)),
                                     ('blocks',np.repeat(np.eye(4,dtype=bool),2,axis=1))]:
                    held=[]
                    for fold,mask in enumerate(masks,1):
                        def err(p):
                            return (calc(p)-obs)[:,~mask].ravel()
                        sols=[least_squares(err,s,bounds=(lo,hi),x_scale='jac',max_nfev=1600,
                              ftol=1e-11,xtol=1e-11,gtol=1e-11) for s in init]
                        good=[r for r in sols if r.success]
                        need(len(good)>0,'all starts failed')
                        best=min(good,key=lambda r:r.cost)
                        if model=='tensor4':
                            need(physical(best.x,f),'tensor prediction without a physical realization')
                        key=[T,*f,model,method,fold]
                        p=best.x
                        fits.append(key+[len(good),int((best.active_mask!=0).sum()),
                            best.cost,*p,*(['']*(4-len(p)))])
                        pred=calc(p)
                        held.append((pred-obs)[:,mask])
                        for j in np.nonzero(mask)[0]:
                            predictions.append(key+[B[j],*obs[:,j],*pred[:,j],*(pred-obs)[:,j]])
                    e=np.concatenate(held,axis=1)
                    need(e.shape==(2,8),'missing holdouts')
                    summary.append([T,*f,model,method,np.mean(e**2)**.5,abs(e).max(),
                                    *np.mean(e**2,axis=1)**.5])
    keys='T_K f1_T f2_T model method '
    save('bar_prediction',keys+'rmse_ohm max_ohm rmse_X rmse_Y',summary)
    save('bar_prediction_folds',keys+'fold converged active_bounds half_sse p1 p2 p3 p4',fits)
    save('bar_prediction_rows',keys+'fold field X Y X_pred Y_pred err_X err_Y',predictions)
    print(len(fits),'paired bar folds,',sum(r[6] for r in fits),'of',len(fits)*3,'starts converged,',
          sum(r[7]>0 for r in fits),'selected solutions with an active bound.')
if __name__=='__main__':
    main()
