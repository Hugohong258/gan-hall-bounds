"""Certification of forced slow/fast mobilities and their sharp ratio.
Only Python's standard library is needed. Each model is tested on all fields.
Excluded models are ruled out on whole continuous intervals by rational
arithmetic. No fitting, optimizer, sampling grid or floating-point comparison
is used in a proof. See the mobility section in the accompanying report.
"""
from math import prod
from pathlib import Path
from certify import (B,X,Y,Bp,Bm,D0,base,check,R,rational_list,outward,save,plus,mult,
                     max_gap,positive_interval,positive_halfline)
import json,argparse
D=X+Y
unit=10000 # m^2/(Vs) to cm^2/(Vs)
rho=R('6.25125804')
def times(poly,c):
    return [a*c for a in poly]
def dot(lam,idx):
    return sum(a*D[i] for a,i in zip(lam,idx))
def dual_margin(lam,idx):
    # A strictly positive margin means no error-1 model can have
    # nonnegative dot product with lam.
    return -dot(lam,idx)-sum(map(abs,lam))
def components(idx,lam,actual):
    for i,w in zip(idx,lam):
        fs=(Bp[i%55],Bm[i%55]) if actual else (B[i%55],)
        for f in fs:yield i,w/len(fs),f
def num(idx,lam,s,p,actual=False):
    """Common-denominator numerator of the dual for a bounded interval.
    s=L+U and p=L*U, or the polarized coefficients used in cubic verification.
    X: 1+((L+U)*q-L*U) B^2 in the numerator.
    Y: B*(L+U-q+L*U*q*B^2) in the numerator.
    """
    P,Q=[0],[1]
    for i,w,f in components(idx,lam,actual):
        den=[1,0,f*f]
        if i<55: val=[1-p*f*f,s*f*f]
        else: val=[s*f,f*(p*f*f-1)]
        P=plus(mult(P,den),mult(Q,times(val,w)))
        Q=mult(Q,den)
    return P
def one_sided(c,kind,actual=False):
    L=R(c['l'])
    U=R(c['u']) if c['u'] is not None else None
    if actual:
        # The paired-field comparison only needs two coarser cutoffs.
        if kind=='slow':L=R(269,unit)
        if kind=='fast':U=R(1376,unit)
    idx=c['i']
    lam=rational_list(c['lam'])
    check(len(lam)==len(idx) and all(0<=i<110 for i in idx),'invalid index')
    # Remove ambiguity from decimal rounding by moving toward positive columns.
    check(0<=idx[0]<55,'first component must be longitudinal')
    lam[0]+=R('1e-18')
    margin=dual_margin(lam,idx)
    check(margin>0,'no separation')
    if kind=='fast':
        check(L==0 and U>0,'fast bound')
        count,depth=positive_interval(num(idx,lam,U,0,actual),0,U)
        return U,margin,count,depth
    check(kind=='slow' and U is None and L>0,'slow bound')
    intercept=sum(w*(1 if i<55 else L*B[i%55]) for i,w in zip(idx,lam))
    check(intercept>=0,'intercept')
    # Columns beside (1,L B) have numerators (q-L)B^2 and B+L*q*B^3.
    # This includes q=L for the free nonnegative vertical drift.
    P,Q=[0],[1]
    for i,w,f in components(idx,lam,actual):
        den=[1,0,f*f]
        val=[-L*f*f,f*f] if i<55 else [f,L*f**3]
        P=plus(mult(P,den),mult(Q,times(val,w)))
        Q=mult(Q,den)
    # Coefficients of P(L+z) for z>=0
    h=[0]
    for a in P[::-1]:h=plus(mult([L,1],h),[a])
    count,depth=positive_halfline(h)
    return L,margin,count,depth
def witness(c,actual=False):
    L=R(c['l'])
    U=R(c['u']) if c['u'] is not None else None
    q,w=map(rational_list,(c['q'],c['v']))
    check(len(q)==len(w)==2 and min(w)>0 and min(q)>L>0,'positive atoms')
    if U is not None:
        check(max(q)<U,'pole support')
        r=sum(w);h=sum((L+U-z)*v for z,v in zip(q,w))
        G=[(z-L)*(U-z)*v for z,v in zip(q,w)]
    else:
        r=R(c['r'])
        h=L*r+sum(w)
        G=[(z-L)*v for z,v in zip(q,w)]
    check(r>0 and h-L*r==sum(g/(z-L) for z,g in zip(q,G)),'lower Schur')
    if U is not None:
        check(U*r-h==sum(g/(U-z) for z,g in zip(q,G)),'upper Schur')
    x=[r+sum(g*f*f/(1+(f*z)**2) for z,g in zip(q,G)) for f in B]
    y=[f*(h-sum(g*z*f*f/(1+(f*z)**2) for z,g in zip(q,G))) for f in B]
    if actual:
        def pair(t,s):
            xx=yy=R(0)
            for f in (t,s):
                xx+=(r+sum(g*f*f/(1+(f*z)**2) for z,g in zip(q,G)))/2
                yy+=f*(h-sum(g*z*f*f/(1+(f*z)**2) for z,g in zip(q,G)))/2
            return xx,yy
        x,y=zip(*(pair(t,s) for t,s in zip(Bp,Bm)))
    e=max_gap(x,y)
    check(e<=1,'pointwise error')
    return L,U,e,x,y
def segment(a,b,i,la,lb):
    """Interpolate the signed weights linearly in L. For every fixed q,
    clearing denominators gives a cubic in normalized L. Check its four
    Bernstein coefficients on the larger interval q in [a, rho*b].
    """
    check(0<a<b and len(la)==len(lb)==len(i) and all(0<=j<110 for j in i),'shape')
    margin=min(dual_margin(la,i),dual_margin(lb,i))
    check(margin>0,'nonpositive margin')
    sa=(1+rho)*a;sb=(1+rho)*b
    paa=rho*a*a;pab=rho*a*b;pbb=rho*b*b
    # Middle Bernstein coefficients are multiplied by 3, preserving signs.
    polys=[num(i,la,sa,paa),
           plus(num(i,lb,sa,paa),times(num(i,la,(sa+sb)/2,pab),2)),
           plus(num(i,la,sb,pbb),times(num(i,lb,(sa+sb)/2,pab),2)),
           num(i,lb,sb,pbb)]
    tests=[positive_interval(t,a,rho*b) for t in polys]
    # Extend the exclusion to the mean of predictions at the two actual fields.
    # |R''(iB)|<=2 sum(G)<=2 r (U-L)^2/4 and r<=X0+1.
    err=(X[0]+1)*((rho*b-a)/2)**2*sum(max(abs(s),abs(t))*((Bp[j%55]-Bm[j%55])/2)**2
                                     for j,s,t in zip(i,la,lb))
    check(margin>err,'paired-field sensitivity')
    return margin,sum(t[0] for t in tests),max(t[1] for t in tests),margin-err
def direct_check(obj,ana,folder):
    """Expand R into independent channels and verify the original Drude
    formula on all fields, without any eigenvalue rounding."""
    table=[]; curves=[]
    for k in ('fast','ratio','rounded'):
        if k=='rounded':
            mu=[R(i,unit) for i in (236,867,1476)]
            n=rational_list(['3.63501','.40925','.42268'])
            C=[a*b/D0 for a,b in zip(mu,n)]
        else:
            u=obj[k]
            q,p=rational_list(u['q'])
            v,w=rational_list(u['v'])
            r=v+w
            mu=[R(u['l']),(v*p+w*q)/r,R(u['u'])]
            check(mu[0]<q<mu[1]<p<mu[2],'interlacing')
            C=[(t-q)*(t-p)/(r*prod(t-j for j in mu if t!=j)) for t in mu]
            n=[D0*a/b for a,b in zip(C,mu)]
        check(min(n)>0 and min(mu)>0,'nonphysical direct channels')
        def forward(f):
            c=[v/(1+(z*f)**2) for z,v in zip(mu,C)]
            re=sum(c);neg_im=sum(t*a*f for t,a in zip(mu,c))
            denom=re*re+neg_im*neg_im
            return re/denom,neg_im/denom
        x,y=zip(*(forward(f) for f in B))
        if k!='rounded':
            check(list(x)==ana[k][3] and list(y)==ana[k][4],'rational Drude reconstruction disagrees')
        e=max_gap(x,y)
        check(e<=1,'direct error')
        table.extend([[k,j+1,t*unit,u,v,e,mu[-1]/mu[0]] for j,(t,u,v) in enumerate(zip(mu,n,C))])
        curves.extend([[k,i,f,x[i],y[i],x[i]-X[i],y[i]-Y[i]] for i,f in enumerate(B)])
    save(folder,'direct_channels',['case','j','mu_cm2_Vs','N_1e13_cm2','C_S','max_error_ohm','ratio'],table)
    save(folder,'direct_points',['case','i','B_T','pred_X','pred_Y','res_X','res_Y'],curves)
    print('Exact partial fractions and a short example passed')
def run(obj,folder):
    folder.mkdir(parents=True,exist_ok=True)
    hi0,me,ce,de=one_sided(obj['fast_exclusion'],'fast')
    lo0,mf,cf,df=one_sided(obj['slow_exclusion'],'slow')
    hp=one_sided(obj['fast_exclusion'],'fast',actual=True)[0]
    lp=one_sided(obj['slow_exclusion'],'slow',actual=True)[0]
    pL,pU,pe,*_=witness(obj['paired_ratio'],actual=True)
    check(rho<pU/pL<R('6.25125805'),'paired ratio witness')
    ana={k:witness(obj[k]) for k in ('fast','slow','ratio')}
    direct_check(obj,ana,folder)
    hi1=ana['fast'][1];lo1=ana['slow'][0]
    rhi=ana['ratio'][1]/ana['ratio'][0]
    check(R('1380.85239366')<hi0*unit<=hi1*unit<R('1380.85239367'),'fast interval')
    check(R('268.96379702')<lo1*unit<=lo0*unit<R('268.96379703'),'slow interval')
    check(rho<rhi<R('6.25125805'),'ratio interval')
    previous=None;rows=[]
    for p in obj['regions']:
        idx=p['i']
        pts=p['nodes']
        check(len(pts)>=2,'missing nodes')
        for n0,n1 in zip(pts,pts[1:]):
            a,b=R(n0[0])/unit,R(n1[0])/unit
            if previous is None:
                check(a*rho<=min(hi0,hp),'uncovered left endpoint')
            else:check(previous==a,'gap')
            margin,leaves,depth,pm=segment(a,b,idx,rational_list(n0[1:]),rational_list(n1[1:]))
            rows.append([a*unit,b*unit,' '.join(map(str,idx)),margin,leaves,depth,pm])
            previous=b
    check(previous is not None and previous>=max(lo0,lp),'uncovered right endpoint')
    save(folder,'mobility_cover',['from_cm2_Vs','to_cm2_Vs','indices','separation_margin','leaves','depth','paired_margin'],rows)
    save(folder,'mobility_points',['case','i','B_T','pred_X','pred_Y','res_X','res_Y'],
        [[k,i,f,x[i],y[i],x[i]-X[i],y[i]-Y[i]] for k,(_,_,e,x,y) in ana.items() for i,f in enumerate(B)])
    out=[['inf_max_cm2_Vs',hi0*unit,hi1*unit,ana['fast'][2],me,ce,de],
         ['sup_min_cm2_Vs',lo1*unit,lo0*unit,ana['slow'][2],mf,cf,df],
         ['inf_ratio',rho,rhi,ana['ratio'][2],min(r[3] for r in rows),sum(r[4] for r in rows),max(r[5] for r in rows)],
         ['paired_inf_ratio',rho,pU/pL,pe,min(r[6] for r in rows),sum(r[4] for r in rows),max(r[5] for r in rows)]]
    save(folder,'mobility',['objective','lower','upper','witness_max_ohm','separation_margin','leaves','depth'],
        [[a,outward(b),outward(c,True),d,e,f,g] for a,b,c,d,e,f,g in out])
    print('Mobility intervals checked on',len(rows),'continuous scale segments')
    for a,b,c,*_ in out: print(a,outward(b),outward(c,True))
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--file',type=Path,default=base/'mobility.json')
    p.add_argument('--out',type=Path,default=base/'checked')
    a=p.parse_args()
    run(json.loads(a.file.read_text(encoding='utf-8')),a.out)
