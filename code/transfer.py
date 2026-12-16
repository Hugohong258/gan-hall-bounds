"""Retrospective transfer between the static 3 K and 20 K Hall-bar panels.
The source fit sees every pair at the source temperature. The target fit
receives only the low-field training prefix. No target high-field ordinate
enters either fit. The model forms were chosen after inspecting these data.
"""
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
import csv
from density import CONV,read,save,need,ROOT,OUT
from predict_bar import starts,predict

def versions():
    with (ROOT/'chang_variants.csv').open(encoding='utf8',newline='') as f:
        source=list(csv.DictReader(f))
    need(len(source)==80,'digitization count')
    result={}
    for j in range(5):
        for T in (3,20):
            table=[r for r in source if int(r['variant'])==j and int(r['T_K'])==T]
            data=np.array([[float(t[x]) for x in ['B_T','X_ohm','Y_ohm']] for t in table]).T
            need(data.shape==(3,8),'temperature input')
            if j==0:
                need(np.array_equal(data,np.array(read(T),float)),'primary table')
            result[j,T]=data
    return result

def fit(fun,x0,lo,hi):
    sol=[least_squares(fun,x,bounds=(lo,hi),x_scale='jac',max_nfev=1600,
            xtol=1e-11,ftol=1e-11,gtol=1e-11) for x in x0]
    good=[r for r in sol if r.success]
    need(good,'no converged fit')
    best=min(good,key=lambda s:s.cost)
    return best.x,len(good),int((best.active_mask!=0).sum()),np.sqrt(np.mean(best.fun**2))

def source_fit(data,f,key):
    # Same scalar parameterization and starting points as in within-trace tests.
    lo,hi,ini=starts(key)
    def fun(p):
        return (predict(data[0],p,f,key)-data[1:]).ravel()
    p,good,edge,rms=fit(fun,ini,lo,hi)
    if key=='free4':
        h=1/(1.602176634e-2*p[:2])
        a=h/(.1*p[2:])
        d=np.zeros(2)
    else:
        h=float(CONV)/np.array(f)
        a=h/(.1*p[:2])
        d=p[2:]
    return h,a,d,good,edge,rms

def curve(B,h,a,c):
    z=a[:,None]+c[:,None]*(B/9)**2+1j*h[:,None]*B
    need((z.real>0).all(),'nonpositive sheet dissipation')
    r=1/(1/z).sum(axis=0)
    return np.array([r.real,r.imag])

def target_fit(data,h,a,d,rule):
    # 'data' is explicitly truncated to the training fields.
    c0=a*d if rule=='absolute' else np.zeros(2)
    frac=d if rule=='fractional' else np.zeros(2)
    lo=np.maximum(1.,1.-c0)
    hi=np.full(2,5000.)
    guesses=np.clip(np.array([a,[550.,350.],[250.,850.]]),lo+.01,hi-.01)
    def fun(p):
        return (curve(data[0],h,p,c0+p*frac)-data[1:]).ravel()
    value,good,edge,rms=fit(fun,guesses,lo,hi)
    return value,c0+value*frac,good,edge,rms

def main():
    OUT.mkdir(exist_ok=True)
    src=[];summary=[];res=[]
    versions_data=versions()
    for j in range(5):
        for T1,T2 in [(3,20),(20,3)]:
            source=versions_data[j,T1]
            target=versions_data[j,T2]
            names=[('scalar4',f) for f in [(166,795),(164,771),(164,819),(168,771),(168,819)]]
            names.append(('free4',(0,0)))
            for key,f in names:
                if j>0 and f!=(166,795):continue
                h,a,d,n,k,r=source_fit(source,f,key)
                lab=[j,T1,T2,*f]
                src.append([*lab,key,*h,*a,*d,*(a*d),n,k,r])
                # Independent convention check via complex sheet impedances.
                fit0=curve(source[0],h,a,a*d)
                need(abs(np.sqrt(np.mean((fit0-source[1:])**2))-r)<1.e-9,'source formula')
                methods=['free_counts'] if key=='free4' else ['absolute','fractional','fixed']
                for rule in methods:
                    for ntrain in (range(1,7) if j==0 and f in [(166,795),(168,819),(0,0)] else [2]):
                        # 'fixed' uses only orbit counts. Its slopes are zero.
                        start=a if rule!='fixed' else np.array([460.,320.])
                        trained=target_fit(target[:,:ntrain].copy(),h,start,d,rule)
                        base,coeff,converged,edge,rms=trained
                        # Only now evaluate against the target test suffix.
                        eligible=target[:,ntrain:]
                        pred=curve(eligible[0],h,base,coeff)
                        err=pred-eligible[1:]
                        index=[*lab,rule,ntrain]
                        summary.append([*index,*base,*coeff,converged,edge,rms,
                              np.sqrt(np.mean(err*err)),np.max(abs(err)),
                              *np.sqrt(np.mean(err**2,axis=1)),*np.max(abs(err),axis=1)])
                        for nn,B in enumerate(eligible[0]):
                            res.append([*index,B,*eligible[1:,nn],*pred[:,nn],*err[:,nn]])
    fields='extraction source_K target_K f1_T f2_T '
    save('transfer_source',fields+'model h1 h2 A10 A20 frac1 frac2 c1 c2 converged active rmse',src)
    save('transfer',fields+'rule train_pairs A10 A20 c1 c2 converged active calibration_rmse '
         'test_rmse test_peak rms_X rms_Y max_X max_Y',summary)
    save('transfer_rows',fields+'rule train_pairs field_T X Y X_pred Y_pred err_X err_Y',res)
    print('Transfer. Source fits:',len(src),'target fits:',len(summary),'test pairs:',len(res))
    print('Starts converged:',sum(t[-3] for t in src)+sum(t[11] for t in summary),
          'of',3*(len(src)+len(summary)), 'active:',sum(t[-2] for t in src)+sum(t[12] for t in summary))

if __name__=='__main__':
    main()
