"""Exact interpolation certificate on a continuous error interval.
Default verification uses the standard library only. Building a new set of
candidate supports (--generate) uses NumPy and SciPy. Each candidate must
pass rational checks independent of its numerical optimization history.
"""
import argparse,json
from pathlib import Path
from certify import R,base,B,X,Y,D0,check,save,holes_dual,predict,max_gap,outward

def prepare(u):
    check(u.get('cap')==0 and 'G' not in u,'wrong model class for envelope')
    e=R(str(u['target']))
    norm,beta,obs,*_=holes_dual(u)
    b=R(u['b'])
    check(b>0 and max_gap(*predict('positive',u))<=e,'not feasible')
    # lower and upper bounds on the maximum drift b, not on N.
    return e,b,obs/beta,norm/beta

def calc(entries):
    pts=sorted(entries)
    rng=[]
    for i,(e,b,w,p) in enumerate(pts[:-1]):
        f,c,a,t=pts[i+1]
        check(e<f and c>b,'order')
        if p<t: raise ValueError('nonconcave ordering of dual lines')
        tests=[e,f]
        if p!=t:
            cross=(a-w)/(p-t)
            if e<cross<f: tests.append(cross)
        # Only the endpoint dual lines are needed. On each linear segment their
        # minimum / primal chord is a ratio of affine functions, hence monotone.
        def ratio(x):
            lb=b+(c-b)*(x-e)/(f-e)
            ub=min(w+p*x,a+t*x)
            check(ub>=lb>0,'incorrect order')
            return ub/lb-1
        gap,x=max((ratio(v),v) for v in tests)
        rng.append((gap,x,e,f))
    return sorted(rng,reverse=True)

def candidate(e):
    import numpy as np
    from scipy.optimize import linprog
    x=np.array(B,float)
    data=np.r_[np.array(X,float),np.array(Y,float)]
    cols=np.r_[np.zeros(len(x)),x]
    fixed=np.c_[np.r_[np.ones(len(x)),np.zeros(len(x))],cols]
    coarse=np.geomspace(1.e-6,2.e4,650)
    nodes=coarse
    # Refine log-mobility nodes adjacent to active primal columns.
    for step in [.045,.003,.0002,.000015]:
        qb=x[:,None]*nodes
        col=x[:,None]/(1+qb*qb)
        A=np.c_[fixed,np.r_[col*qb,col]]
        scale=np.max(abs(A),axis=0)
        res=linprog(np.r_[0.,-1.,np.zeros(len(nodes))],np.r_[A/scale,-A/scale],
            np.r_[data,-data]+float(e)-5.e-8,method='highs',
            options={'primal_feasibility_tolerance':1.e-8,'dual_feasibility_tolerance':1.e-10})
        if not res.success:
            if 'obj' in locals(): break
            raise ArithmeticError(res.message)
        coef=res.x/scale
        active=coef[2:]>0
        v=res.ineqlin.marginals[len(data):]-res.ineqlin.marginals[:len(data)]
        v/=np.abs(v).sum()
        vec=lambda a:[format(i,'.16g') for i in a]
        obj=dict(cap=0,target=str(e),r=str(coef[0]),b=str(coef[1]),q=vec(nodes[active]),
                 w=vec(coef[2:][active]),ix=np.nonzero(v[:55])[0].tolist(),iy=np.nonzero(v[55:])[0].tolist(),lam=vec(v[v!=0]))
        nodes=np.unique(np.r_[coarse,(nodes[active,None]*np.exp(np.linspace(-step,step,35))).ravel()])
    # Correct the dual on the continuum by adding one positive Hall column.
    # Restriction to positive q means any positive transverse coefficient helps.
    raw=list(obj['lam'])
    yy=obj['iy']
    j=28
    if j not in yy:
        yy.append(j)
        raw.append('0')
    loc=len(obj['ix'])+yy.index(j)
    for p in range(12,1,-1):
        obj['lam']=list(raw)
        obj['lam'][loc]=str(R(raw[loc])+R(1,10**p))
        try: item=prepare(obj)
        except ArithmeticError:continue
        check((item[2]+e*item[3])/item[1]-1<R('.0005'),'support inaccurate')
        return obj,item
    raise ArithmeticError('unable to certify grid candidate')

def verify(entries,target):
    pts=sorted(entries)
    check(pts[0][0]==R('.6') and pts[-1][0]==2,'wrong interval')
    rng=calc(entries)
    worst=rng[0]
    check(worst[0]<R('0.001'),'coverage')
    print('continuous interval',len(pts),'supports, worst certified ratio minus one',float(worst[0]),'at',float(worst[1]))
    target.mkdir(parents=True,exist_ok=True)
    save(target,'envelope',['tolerance_ohm','primal_drift_lower','dual_intercept','dual_slope','n_min_lower','n_min_upper'],
        [(e,b,w,p,outward(D0/(w+p*e)),outward(D0/b,True)) for e,b,w,p in pts])
    save(target,'segments',['left','right','max_width_over_lower','at_tolerance'],[(e,f,outward(g,True),x) for g,x,e,f in sorted(rng,key=lambda a:a[2])])
    return pts

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,default=base/'checked')
    p.add_argument('--generate',action='store_true')
    p.add_argument('--file',type=Path,default=base/'envelope.json')
    opt=p.parse_args()
    original=json.loads((base/'certificates.json').read_text(encoding='utf-8'))
    pts=[prepare(original[k]) for k in ['n06','n075','n1','n15','n2']]
    if opt.generate:
        extra=[]
        for _ in range(120):
            g,z,e,f=calc(pts)[0]
            if g<R('.00095'): break
            mid=min(max(z,e+(f-e)/5),f-(f-e)/5)
            v=R(round(mid*10**7),10**7)
            obj,point=candidate(v)
            extra.append(obj)
            pts.append(point)
            print(len(pts),float(g),float(v),flush=True)
        verify(pts,opt.out)
        (base/'proposed_envelope.json').write_text(json.dumps(extra,indent=2),encoding='utf-8')
    else:
        pts.extend(prepare(u) for u in json.loads(opt.file.read_text(encoding='utf-8')))
        verify(pts,opt.out)
if __name__=='__main__': main()
