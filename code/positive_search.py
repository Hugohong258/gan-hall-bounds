"""Search for a primal and dual certificate on an unbounded mobility range.
A coarse trial grid suggests support and active observations only. The
independent verifier uses rational arithmetic and no mobility grid.
"""
from pathlib import Path
import json
import mpmath as mp
from record_check import bar
from density import CONV,need

# T, fixed sum (zero means optimize the sum at 1 ohm), active rows,
# weights for the initial dual vector, initial R, variable, poles, masses.
SEEDS=[
 (3,0,[0,7,10,11,15],[.2097,-.2097,.3339,.02635,-.01247],192.42,11.506,[.14274,.75],[7.53,.154]),
 (2,0,[3,7,12,13],[.2427,-.2427,.15075,.02817],207.7,11.048,[.14325],[7.75]),
 (20,0,[1,7,10],[.2145,-.2145,.3333],213.26,11.8,[.13082],[5.77]),
 (17,0,[3,7,11,12],[.2502,-.2502,.0027,.1831],234.13,11.56,[.1371],[6.99]),
 (3,987,[2,7,10,15],[.3168,-.3168,.1614,.2051],193.2,3.634,[.2043],[7.83]),
 (2,987,[2,3,7,15],[.0228,.3261,-.3489,.3022],208.75,5.322,[.2457],[8.42]),
 (20,987,[2,7,10,15],[.3169,-.3169,.201,.1654],214.,3.019,[.1834],[5.72]),
 (17,987,[3,7,10,15],[.3543,-.3543,.0349,.2565],233.66,3.75,[.2093],[7.64])]

def solve(T,cap,active,v0,R0,a0,t0,w0):
    mp.mp.dps=70
    B,X,Y=[[mp.mpf(q.numerator)/q.denominator for q in col] for col in bar(T)]
    obs=X+Y
    L=[1]*8+[0]*8
    H=[0]*8+B
    signs=[1 if x>0 else -1 for x in v0]
    m=len(t0)
    def k(j,t):
        x=B[j%8]
        return (t*x*x if j<8 else x)/(1+(t*x)**2)
    def dk(j,t):
        x=B[j%8]
        return (x*x*(1-(t*x)**2) if j<8 else -2*t*x**3)/(1+(t*x)**2)**2
    def fun(*args):
        R,a,*v=args
        b,err=(mp.mpf(CONV.numerator)/(CONV.denominator*cap),a) if cap else (a,1-mp.mpf('1.e-12'))
        t,w,v=v[:m],v[m:2*m],v[2*m:]
        def dot(f):
            return sum(g*f(i) for i,g in zip(active,v))
        eq=[R*L[i]+b*H[i]+sum(y*k(i,z) for y,z in zip(w,t))-obs[i]-s*err
            for i,s in zip(active,signs)]
        eq+=[dot(lambda i:L[i]),(sum(x*y for x,y in zip(v,signs)) if cap else dot(lambda i:H[i]))-1]
        for r in t:
            eq.extend([dot(lambda i:k(i,r)),dot(lambda i:dk(i,r))])
        return eq
    sol=mp.findroot(fun,(R0,a0,*t0,*w0,*v0),verify=True)
    need(max(map(abs,fun(*sol)))<mp.mpf('1e-50'),'support search')
    values=[mp.nstr(u,33) for u in sol]
    R,a,*v=values
    return dict(T=T,cap_T=cap,R=R,optimum=a,tau=v[:m],weights=v[m:2*m],indices=active,dual=v[2*m:])

if __name__=='__main__':
    records=[solve(*seed) for seed in SEEDS]
    file=Path(__file__).with_name('proposed_positive.json')
    file.write_text(json.dumps(records,indent=2)+'\n',encoding='utf8')
    for r in records:print(r['T'],r['cap_T'],r['optimum'],*r['tau'])
