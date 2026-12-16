"""Optional reconstruction of the witness candidates, using mpmath.
The candidates are checked from scratch, in exact rational arithmetic, by certify.py.
Run from a copy of this directory. Writes proposed.json, never replaces certificates.json.
Fields and coefficients in SI. Indices refer to the center-outward averaged data.
"""
import csv, json, hashlib, sys
from pathlib import Path
import mpmath as mp
mp.mp.dps=68
base=Path(__file__).resolve().parent
M=mp.mpf
def load():
    raw=(base/'data.csv').read_bytes()
    if hashlib.md5(raw).hexdigest()!='0da57a2b27bed416c91ff77d658fe159': raise ValueError('Unexpected file')
    t=[list(map(M,row)) for row in list(csv.reader(raw.decode().splitlines()))[1:]]
    return tuple(zip(*[[(p[0]-n[0])/2,(p[1]+n[1])/2,(p[2]-n[2])/2,p[0],-n[0]] for p,n in zip(t[54:],t[54::-1])]))
B,X,Y,P,N=load()
paired='--paired' in sys.argv
def s(x): return mp.nstr(x,36)
def numbers(seq):return list(map(s,seq))
def holes(dx,dy,init,dual_init,cap=0,eps=None):
    # KKT equations. Fixed reciprocal density b for distance tests.
    # Otherwise fix error and allow b to vary for minimum density.
    b0=1/(M('1.602176634e-19')*M('1e17')*cap) if cap else M(0)
    k=(len(init)-2)//2
    z=dx+[55+j for j in dy]
    signs=[mp.sign(val) for val in dual_init]
    def calc(*u):
        r=u[0]
        b,e=(b0,u[1]) if eps is None else (u[1],M(str(eps))-M('1e-12'))
        q,w=u[2:2+k],u[2+k:2+2*k]
        lam=u[2+2*k:]
        diffs=[]
        def kernel(i,v):
            fs=(P[i%55],N[i%55]) if paired else (B[i%55],)
            return sum((f*f*v if i<55 else f)/(1+(f*v)**2) for f in fs)/len(fs)
        def deriv(i,v):
            fs=(P[i%55],N[i%55]) if paired else (B[i%55],)
            return sum((f*f*(1-f*f*v*v) if i<55 else -2*v*f**3)/(1+(f*v)**2)**2 for f in fs)/len(fs)
        for j,i in enumerate(z):
            err=(r-X[i] if i<55 else b*B[i%55]-Y[i%55])
            err+=sum(v*kernel(i,t) for t,v in zip(q,w))
            diffs.append(err-signs[j]*e)
        return tuple(diffs+[sum(lam[:len(dx)]),sum(a*v for a,v in zip(signs,lam))-1]+
                [sum(v*kernel(i,t) for v,i in zip(lam,z)) for t in q]+
                [sum(v*deriv(i,t) for v,i in zip(lam,z)) for t in q])
    sol=list(mp.findroot(calc,[M(str(v)) for v in init+dual_init],maxsteps=60,tol=M('1e-56')))
    r=sol[0]; b,e=(b0,sol[1]) if eps is None else (sol[1],M(str(eps))-M('1e-12'))
    print('holes',cap,eps, 'norm',s(e),'drift',s(b))
    q=sol[2:k+2];w=sol[k+2:2*k+2];la=sol[2*k+2:]
    assert all(mp.sign(x)==t for x,t in zip(la,signs))
    return dict(cap=cap,target=eps,r=s(r),b=s(b),q=numbers(q),w=numbers(w),
                ix=dx,iy=dy,lam=numbers(la))
def dual_pair():
    def diff(r,h,c,q,e):
        return tuple([r+c*B[j]**2/(1+q*q*B[j]**2)-X[j]-d*e for j,d in [(0,1),(45,-1),(54,1)]]+
            [h*B[j]-q*c*B[j]**3/(1+q*q*B[j]**2)-Y[j]-d*e for j,d in [(44,1),(54,-1)]])
    sol=list(mp.findroot(diff,(340,26,.98,.0828,1.16)))
    print('two',numbers(sol))
    return dict(zip(['r','h','c','q'],numbers(sol[:-1])))
def mixed():
    idx=[0,9,22,33,43,51]
    def diff(r,e,q,t,c,d):
        return tuple(r+c*B[i]**2/(1+(q*B[i])**2)+d*B[i]**2/(1+(t*B[i])**2)-X[i]-sign*e for i,sign in zip(idx,[-1,1,-1,1,-1,1]))
    r,e,q,t,c,d=mp.findroot(diff,(338.75051,.0978,.1024,165.,1.161,6260))
    print('mixed',s(e))
    return dict(ix=idx,r=s(r),q=numbers([q,t]),G=numbers([c,d]),
        b='17.65738244',w=['8.52569381','22.47458884'])
def build():
    out={}
    out['two']=dual_pair()
    out['holes']=holes([7,10,33,47,48,54],[38,50],
        [339.4006,.55839,.01243,.1295,38.5,19.45,7.127,1.885],
        [.002,.0038,.1585,-.1888,-.11406,.13852,.2921,-.1021])
    out['cap4']=holes([33,50,52],[42,54],
        [340.0386,1.26686,.09026,.54,10.775,.696],[.218144,-.08737,-.130774,.42113,-.14258],cap=4)
    out['cap5']=holes([10,32,47,54],[38,39,54],
        [339.582,.74947,.046949,.1470,23.68,9.376,4.79,2.23],
        [.00784,.19057,-.2965,.098078,.16404,.15117,-.09179],cap=5)
    out['n1']=holes([33,34,47],[41,42,54],
        [339.694,14.767,.08121,.431,11.23,1.06],[.05728,.18346,-.24074,.33127,.05215,-.13510],eps=1)
    out['n075']=holes([10,32,47,54],[38,39,54],
        [339.58,12.493,.04697,.14693,23.58,9.38,4.78,2.21],
        [.00785,.19057,-.29649,.09807,.16448,.15077,-.09178],eps=.75)
    out['n06']=holes([7,10,33,47,54],[38,51],
        [339.4457,6.576,.02025,.1322,31.6,13.255,6.7667,1.588],
        [.00136,.00547,.1704,-.302,.12489,.29777,-.09797],eps=.60)
    out['n15']=holes([3,6,32,54],[41,42,54],
        [340.34,15.96,.0958,.6705,96.,10.674,.381,2.05],
        [.000856,.001416,.2175,-.21978,.26252,.18295,-.11498],eps=1.5)
    out['n2']=holes([3,7,32,33,54],[41,54],
        [340.84378,16.59412,.106127,.660676,69.4,10.4075,.18912,1.597],
        [.000575,.00259,.22491,.003838,-.23191,.44281,-.09336],eps=2)
    out['mixed']=mixed()
    out['mix3']=dict(r='338.961941',q=['0.10375052697631933'],G=['1.17523019'],b='17.76775987',w=['8.42522167'])
    if paired: return {k:v for k,v in out.items() if 'lam' in v}
    out['even']=holes([34,46,48],[38,42,54],
        [339.725,14.802,.08094,.3892,11.1242,1.1048],[.23643,-.08776,-.14867,.04593,.33909,-.14211],eps=1)
    out['odd']=holes([33,47],[37,41,54],
        [339.587,14.774,.08127,.4717,11.231,1.186],[.237,-.237,.02874,.3651,-.13213],eps=1)
    return out
if __name__=='__main__':
    (base/('proposed_pairs.json' if paired else 'proposed.json')).write_text(json.dumps(build(),indent=2),encoding='utf-8')
