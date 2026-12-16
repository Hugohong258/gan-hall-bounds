"""Exact common-shape test and held-out predictions on sample C.
Resistance units are raw ohms. No W/L, angular assignment or density
is inferred. The admissible scalar functions deliberately relax the
physical sign and joint-coefficient conditions of the two-channel model.
"""
from density import Q,ROOT,need,rows,save
from itertools import combinations
from functools import lru_cache
from hashlib import sha256
from math import isqrt

S=10**10    # input resistance grid in inverse ohms
T=10**7     # inverse ohms for reported tolerance brackets
UNIT=S//T
MAIN=tuple(range(10,111,10))
ALL=tuple(range(1,112))
TRAIN=MAIN[::2]
TEST=MAIN[1::2]

def txt(i):
    return '%d.%07d'%divmod(i,T)
def root(x):
    return txt(isqrt(int(T*T*x)))
def integer(value):
    n=Q(value)*S
    need(n.denominator==1,'input scale')
    return int(n)

def get_data():
    checks={'sample_c.csv':'23f1d440f59fe3d5cb2311a3645bc9a0164280088358c34c7aca10d79312e7c2',
            '../sample_c_plan.md':'9b1bbb976d14034d8ebb2e9b74a29de08d0c843f11fb774dba5a757c4b370d2a'}
    for p,h in checks.items():
        need(sha256((ROOT/p).read_bytes()).hexdigest()==h,p)
    records=rows('sample_c')
    need(len(records)==44*225,'full signed input')
    for j,scan in enumerate(range(15,102,2)):
        part=records[j*225:(j+1)*225]
        minute=part[0]['minute']
        raw=[]
        for k,r in enumerate(part,-112):
            need(int(r['scan'])==scan and int(r['step'])==k and r['minute']==minute,'order')
            raw.append([integer(r[v]) for v in ('Rx1','Ry1','Rx2','Ry2')])
        traces=[]
        for i in range(4):
            v=[raw[112+k][i]+(-1)**i*raw[112-k][i] for k in range(113)]
            need(all(a%2==0 for a in v),'paired scale')
            traces.append([a//2 for a in v])
        temps=[Q(r['Tpot_K']) for r in part]
        yield scan,minute,traces,min(temps),max(temps)

@lru_cache(None)
def weights(ids,hall):
    i,j,k=ids
    x,y,z=i*i,j*j,k*k
    # Middle point of an affine line in G=(B^2-1)/(1-w+wB^2).
    # Multiply by the positive denominators. At w=0 and 1 these are
    # proportional to 10^6 and (9*index)^2 with the same scale.
    v=[y-z,z-x,x-y]
    if hall:v=[v[0]*j*k,v[1]*i*k,v[2]*i*j]
    a=tuple(c*1000000 for c in v)
    b=tuple(c*81*k*k for c,k in zip(v,ids))
    return a,b,sum(map(abs,a))*UNIT,sum(map(abs,b))*UNIT

def triple(u,component,ids):
    a,b,e,f=weights(ids,component%2)
    i,j,k=ids
    n=a[0]*u[i]+a[1]*u[j]+a[2]*u[k]
    m=b[0]*u[i]+b[1]*u[j]+b[2]*u[k]
    return (n,m,e,f,component,*ids)

def monotonic(u,component,grid):
    # Largest downward excursion gives the nonnegative-slope condition.
    value=0;m=grid[0];pair=(m,m)
    for j in grid[1:]:
        if u[m]-u[j]>value:value=u[m]-u[j];pair=(m,j)
        if u[j]>u[m]:m=j
    return (value,value,2*UNIT,2*UNIT,component,pair[0],0,pair[1])

def constraints(traces,indices,grid):
    result=[]
    for idx in indices:
        u=traces[idx]
        if idx%2==0:result.append(monotonic(u,idx,grid))
        result.extend(triple(u,idx,x) for x in combinations(grid,3))
    return result

def limits(test,eps,details=False):
    # A constraint has a numerator linear in w and an error weight linear
    # in w. Intersect the half-intervals. Cross-products stay integer.
    ll,ld,ul,ud=0,1,1,1
    left=right=None
    for q in test:
        n,m,d,f=q[:4]
        x,y=d*eps,f*eps
        if -x<=n<=x and -y<=m<=y:continue
        for a,b in ((n-x,m-y),(-n-x,-m-y)):
            if a>0:
                if b>0:return (None,None,q,q) if details else None
                if a*ld>ll*(a-b):ll,ld,left=a,a-b,q
            elif b>0 and (-a)*ud<ul*(b-a):
                ul,ud,right=-a,b-a,q
        if ll*ud>ul*ld:return (None,None,left,right) if details else None
    if details:return Q(ll,ld),Q(ul,ud),left,right
    return ll,ld,ul,ud

def optimum(test):
    lo,hi=-1,4096*T
    need(limits(test,hi) is not None,'bracket')
    while hi-lo>1:
        m=(lo+hi)//2
        if limits(test,m) is not None:hi=m
        else:lo=m
    a,b,_,_=limits(test,hi,True)
    # Tie rule. Use the smallest feasible compactified scale at E_upper.
    need(a is not None and 0<=a<=b<=1,'profile endpoint')
    if lo>=0:
        l,u,p,q=limits(test,lo,True)
        need(l is None and u is None and p and q,'infeasibility witness')
        need(limits([p,q],lo) is None,'two active inequalities')
    else:p=q=None
    return hi,a,b,p,q

def verify_axis(u,idx,grid,w,eps):
    # Independent feasibility check via intersection of all pairwise
    # intervals of slopes. A violation involves at most four points.
    de={k:(w.denominator-w.numerator)*1000000+w.numerator*81*k*k for k in grid}
    e=eps*UNIT
    li=hi=None
    hall=idx%2
    for i,j in combinations(grid,2):
        if hall:
            h=i*u[j]-j*u[i];err=(i+j)*e;d=i*j*(j*j-i*i)
        else:
            h=u[j]-u[i];err=2*e;d=j*j-i*i
        sc=de[i]*de[j]
        x=(h-err)*sc;y=(h+err)*sc
        if li is None or x*ld>lv*d:li=(i,j);lv=x;ld=d
        if hi is None or y*hd<hv*d:hi=(i,j);hv=y;hd=d
    if not hall and hv<0:return hi
    if lv*hd>hv*ld:return tuple(sorted(set(li+hi)))
    return None

def profile(traces,indices,grid,seed=None):
    # For the long grid solve a smaller relaxation, then add violated
    # triple constraints. A final full-grid witness closes the bracket.
    if seed is None:seed=grid
    need(set(seed)<=set(grid),'seed subset')
    system=constraints(traces,indices,seed)
    if grid!=seed:
        system+=[monotonic(traces[j],j,grid) for j in indices if not j%2]
    for loop in range(100):
        ans=optimum(system)
        hi,a,b,p,q=ans
        add=[]
        for idx in indices:
            miss=verify_axis(traces[idx],idx,grid,a,hi)
            if miss:
                extra=constraints(traces,[idx],miss)
                need(len(extra)>0,'witness row')
                add.extend(extra)
        if not add:return ans+(loop,)
        system.extend(add)
    raise RuntimeError('unresolved exchange')

def name(tag):
    return '-' if tag is None else ['X1','Y1','X2','Y2'][tag[4]]+'_'+'_'.join(str(v) for v in tag[5:])

def scores(traces,pair,w):
    ix=2*(pair-1)
    B={k:Q(9*k,1000) for k in MAIN}
    G={k:(v*v-1)/(1-w+w*v*v) for k,v in B.items()}
    total=[];sgn=0;coeffs=[]
    for side in (0,1):
        y=traces[ix+side]
        # Two real normal equations in each component, fitted only on TRAIN.
        r={k:B[k] if side else Q(1) for k in MAIN}
        data=[(r[k],r[k]*G[k],Q(y[k],S)) for k in TRAIN]
        aa=sum(x*x for x,t,o in data);bb=sum(t*t for x,t,o in data)
        ab=sum(x*t for x,t,o in data);ay=sum(x*o for x,t,o in data)
        by=sum(t*o for x,t,o in data);det=aa*bb-ab*ab
        need(det>0,'regression rank')
        p=(bb*ay-ab*by)/det;q=(aa*by-ab*ay)/det
        if not side:sgn=int(q<0)
        coeffs.extend([p,q])
        total.append([r[k]*(p+q*G[k])-Q(y[k],S) for k in TEST])
    return total,sgn,coeffs

def interpolation(traces,pair):
    errs=[]
    for j in [2*(pair-1),2*pair-1]:
        u=traces[j]
        errs.append([Q(u[k-10]+u[k+10]-2*u[k],2*S) for k in TEST])
    return errs

def rms(x):
    return root(sum(d*d for d in x)/len(x))

def evaluate():
    result=[];pred=[];points=[];raw=[];diagnostics=[]
    for scan,minute,traces,low,high in get_data():
        fits={}
        for label,grid in [('main',MAIN),('trim',MAIN[2:]),('full',ALL),('train',TRAIN)]:
            cases=[('pair1',[0,1]),('pair2',[2,3])]
            if label!='train':cases.append(('joint',[0,1,2,3]))
            if label=='main':
                cases.extend([('X1',[0]),('Y1',[1]),('X2',[2]),('Y2',[3])])
            for group,idx in cases:
                hi,a,b,p,q,loops=profile(traces,idx,grid,MAIN if label=='full' else None)
                fits[label,group]=a
                result.append([scan,minute,label,group,txt(max(0,hi-1)),txt(hi),
                       str(a),str(b),name(p),name(q),loops])
        for i in (1,2):
            n=2*(i-1)
            scatter=[]
            for k in MAIN:
                data=[];e=[]
                for u in traces[n:n+2]:
                    data.append(Q(u[k],S))
                    e.append(Q(2*u[k]-u[k-1]-u[k+1],2*S))
                scatter.extend(e)
                raw.append([scan,minute,i,k,'%.3f'%(k*.009),*['%.11f'%float(x) for x in data+e]])
            diagnostics.append([scan,minute,i,float(low),float(high),rms(scatter),
                                '%.9f'%float(max(map(abs,scatter)))])
            for rule,key in [('carry',3-i),('own',i),('zero',None),('interpolate',None)]:
                w=fits['train','pair'+str(key)] if key else Q(0)
                if rule=='interpolate':
                    both=interpolation(traces,i)
                    flag='';par=[]
                else:
                    both,flag,par=scores(traces,i,w)
                errors=both[0]+both[1]
                pred.append([scan,minute,3-i,i,rule,str(w) if rule!='interpolate' else '',
                     flag,rms(errors),rms(both[0]),rms(both[1]),'%.8f'%float(max(map(abs,errors))),
                     *(['%.11g'%float(o) for o in par] or ['']*4)])
                for k,dx,dy in zip(TEST,*both):
                    points.append([scan,minute,3-i,i,rule,k,'%.3f'%(k*.009),
                                   '%.10f'%float(dx),'%.10f'%float(dy)])
    need(len(pred)==352 and len(points)==1760 and len(raw)==968,'raw shape and prediction counts')
    save('sample_c_profile','scan minute grid group E_lower E_upper w_low w_high anchor1 anchor2 exchanges',result)
    save('sample_c_transfer','scan minute source target rule w negative_slope rms rms_X rms_Y peak ax cx ay cy',pred)
    save('sample_c_errors','scan minute source target rule step B err_X err_Y',points)
    save('sample_c_pairs','scan minute channel step B X Y local_X local_Y',raw)
    save('sample_c_local','scan minute channel Tpot_min Tpot_max rms peak',diagnostics)
    print('PASS. Sample C,',len(result),'profile brackets, 88 transfers, 264 comparisons.')
if __name__=='__main__':
    evaluate()
