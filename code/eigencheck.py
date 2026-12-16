"""Independent high-precision diagnostic. Rebuild physical Drude channels
from each arrow matrix with mpmath, then recompute complex resistances from
the public CSV. Does not call any functions from the interval verifier.
Optional. Must run certify.py, envelope.py and mobility.py first.
"""
from pathlib import Path
from csv import reader,DictReader,writer
import json
import mpmath as mp
mp.mp.dps=78
M=mp.mpf
here=Path(__file__).resolve().parent
store=here/'checked'
charge=M('1.602176634e-19')
scale=charge*10**17
def load(name):return json.loads((here/(name+'.json')).read_text(encoding='utf-8'))
def read(name):
    with (store/(name+'.csv')).open(encoding='utf-8') as f:return list(DictReader(f))
with (here/'data.csv').open(encoding='utf-8') as f:
    b,x,y=map(list,zip(*[list(map(M,row)) for row in list(reader(f))[1:]]))
epts=[]
for j in range(55):
    a,c=54-j,54+j
    field=(b[c]-b[a])/2
    observed=mp.mpc((x[c]+x[a])/2,(y[c]-y[a])/2)
    epts.append((field,observed))
def require(cond,s):
    if not cond:raise ArithmeticError('Independent check failed: '+s)
def mat(name,obj):
    if name in ('ratio','fast','slow','paired_ratio'):
        p=list(map(M,obj['q']));v=list(map(M,obj['v']))
        low=M(obj['l'])
        if obj['u'] is None:
            r=M(obj['r']);h=low*r+sum(v)
            g=[w*(t-low) for t,w in zip(p,v)]
        else:
            high=M(obj['u']);r=sum(v)
            h=sum(w*(high+low-t) for w,t in zip(v,p))
            g=[w*(high-t)*(t-low) for w,t in zip(v,p)]
    else:
        r=M(obj['r'])
        if name=='two':
            g=[M(obj['c'])];p=[M(obj['q'])];h=M(obj['h'])
        else:
            p=list(map(M,obj['q']));v=list(map(M,obj['w']))
            b=M(obj['b']) or M('1e-14')
            h=b+sum(v)
            if 'G' in obj:
                h=M(obj['b'])+sum(v)
                poles=[];g=[]
                for t,w,G in zip(p,v,map(M,obj['G'])):
                    for sig in [1,-1]:
                        Gs=(G+sig*t*w)/2
                        if Gs>0:
                            poles.append(sig*t);g.append(Gs)
                p=poles
            else:g=[w*t for t,w in zip(p,v)]
    mat=mp.diag([h/r]+p)
    for j,t in enumerate(g,1):
        mat[j,0]=mat[0,j]=mp.sqrt(t/r)
    return r,h,p,g,mat
def test(k,u):
    r,h,p,g,a=mat(k,u)
    mu,V=mp.eigsy(a)
    C=[V[0,j]**2/r for j in range(len(mu))]
    n=[w/(scale*abs(m)) for m,w in zip(mu,C)]
    require(min(n)>0,k+' nonpositive density')
    if k not in ('mix3','mixed'):require(min(mu)>0,k+' wrong polarity')
    def forward(B):
        z=mp.mpc(0,B)
        magnetoresistance=1/sum(scale*v*abs(m)/(1+z*m) for v,m in zip(n,mu))
        algebraic=r+h*z-sum(G*z*z/(1+z*t) for G,t in zip(g,p))
        return magnetoresistance,abs(magnetoresistance-algebraic)
    err=gap=M(0)
    for j,(field,observed) in enumerate(epts):
        value,e=forward(field)
        gap=max(gap,e)
        if k=='paired_ratio':
            value=(forward(b[54+j])[0]+forward(-b[54-j])[0])/2
        delta=value-observed
        err=max(err,abs(delta.real),abs(delta.imag))
    require(gap<M('1e-55'),k+' identity mismatch')
    if k in ('fast','slow','ratio','paired_ratio','even','odd','n1'):
        if k not in ('even','odd'):require(err<=1,k+' above 1 ohm')
    if u.get('target') is not None and k not in ('even','odd'):
        require(err<=M(str(u['target'])),k+' threshold')
    if 'b' in u and k not in ('mix3','mixed'):
        drift=M(u['b']) or M('1e-14')
        require(abs(sum(n)*scale*drift-1)<M('1e-48'),k+' density')
    records=[[k,j+1,mu[j]*10000,n[j],C[j],err,gap] for j in range(len(mu))]
    return err,gap,records
objs=load('certificates')
mob=load('mobility')
objs.update({k:mob[k] for k in ['fast','slow','ratio','paired_ratio']})
reference=read('brackets')
for j,u in enumerate(load('envelope')):objs['density_'+str(j)]=u
rows=[];gaps=[]
for k,u in objs.items():
    err,gap,rec=test(k,u)
    for val in reference:
        if val['model']==k:
            require(abs(err-M(val['witness_max_error_ohm']))<M('1e-13'),k+' CSV mismatch')
    rows+=rec
    gaps.append(gap)
with (store/'physical_channels.csv').open('w',encoding='utf-8',newline='') as f:
    out=writer(f);out.writerow(['case','index','signed_mu_cm2_Vs','n_1e13_cm2','C_S','max_ohm','complex_check_gap'])
    out.writerows([[k,i]+[mp.nstr(t,22) for t in a] for k,i,*a in rows])
print('High-precision channel reconstructions:',len(objs),'cases,',len(rows),'channels. Largest complex gap:',mp.nstr(max(gaps),4))
