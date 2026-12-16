"""Check continuum bounds on the public GaN example, standard library only.
No optimization package is used here. All comparisons proving the bounds are
between exact rationals. Floats are used only to format CSV output and messages.

Data: Joseph Dill, Chuan Chang, Debdeep Jena, Huili Xing, 2025, Zenodo v1,
https://doi.org/10.5281/zenodo.17673936, CC BY 4.0. data.csv is unchanged.
Inputs: data.csv, certificates.json. Outputs are written to the specified folder.
"""
from fractions import Fraction as R
from pathlib import Path
from math import prod, comb, lcm
import csv, json, hashlib, argparse

base=Path(__file__).resolve().parent
def check(cond,msg):
    if not cond: raise ArithmeticError(msg)
def read_points():
    raw=(base/'data.csv').read_bytes()
    check(hashlib.sha256(raw).hexdigest()=='64fc3e418f49d544f6a0f89d9dad6428fc4e213b102022e9df9ecd8053732875','CSV mismatch')
    rows=[list(map(R,row)) for row in list(csv.reader(raw.decode().splitlines()))[1:]]
    check(len(rows)==109,'count')
    return tuple(zip(*[((p[0]-n[0])/2,(p[1]+n[1])/2,(p[2]-n[2])/2,p[0],-n[0])
                       for p,n in zip(rows[54:],rows[54::-1])]))
B,X,Y,Bp,Bm=read_points()
D0=1/(R('1.602176634e-19')*10**17) # N in 10^13 cm^-2, drift b in ohm/T
def save(folder,name,header,rows):
    with (folder/(name+'.csv')).open('w',newline='',encoding='utf-8') as out:
        w=csv.writer(out)
        w.writerow(header)
        for row in rows: w.writerow([float(t) if isinstance(t,R) else t for t in row])
def rational_list(a): return list(map(R,a))
def outward(x,upper=False,digits=11):
    if x is None:return ''
    m=10**digits
    i=-((-x*m)//1) if upper else (x*m)//1
    whole,frac=divmod(abs(i),m)
    return ('-' if i<0 else '')+f'{whole}.{frac:0{digits}d}'
def plus(a,b):
    c=list(a)+[0]*max(0,len(b)-len(a))
    for i,x in enumerate(b):c[i]+=x
    return c
def mult(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
def power(p,n):
    r=[1]
    for _ in range(n):r=mult(r,p)
    return r

def positive_halfline(poly):
    """Prove P(v)>=0 for v>=0. Bernstein coeffs of (1-t)^n P(t/(1-t))
    are p_i/C(n,i). Exact midpoint subdivision, scaled by a common denominator.
    Returns number of leaf intervals and maximum depth of the positivity proof.
    """
    p=list(poly)
    while len(p)>1 and p[-1]==0:p.pop()
    n=len(p)-1
    w=[R(x)/comb(n,i) for i,x in enumerate(p)]
    denom=lcm(*(x.denominator for x in w))
    stack=[([int(x*denom) for x in w],0)]
    leaves=depth=0
    while stack:
        a,d=stack.pop()
        if min(a)>=0:
            leaves+=1
            depth=max(depth,d)
            continue
        check(a[0]>=0 and a[-1]>=0 and d<180,'negative polynomial or no proof')
        # de Casteljau at 1/2. Both children scaled by 2^n.
        u=[a[0]<<n];v=[a[-1]<<n]
        for j in range(1,n+1):
            a=[x+y for x,y in zip(a,a[1:])]
            u.append(a[0]<<(n-j))
            v.append(a[-1]<<(n-j))
        stack.extend(((u,d+1),(v[::-1],d+1)))
    return leaves,depth

def positive_interval(poly,lo,hi):
    # v=(lo+hi*x)/(1+x), 0<=x<=infinity
    p=[0]
    for i,c in enumerate(poly):
        term=mult(power([lo,hi],i),power([1,1],len(poly)-1-i))
        p=plus(p,[c*a for a in term])
    return positive_halfline(p)

def max_gap(x,y):
    return max(max(abs(a-b) for a,b in zip(x,X)),max(abs(a-b) for a,b in zip(y,Y)))
def predict(case,u,fields=B):
    r=R(u['r'])
    check(r>0,'intercept')
    if case=='two':
        c,h,q=(R(u[key]) for key in ('c','h','q'))
        check(q>0 and c>0 and h>c/q,'two positive eigenvalues')
        mr=[c*t*t/(1+(t*q)**2) for t in fields]
        return [r+f for f in mr],[t*(h-q*f) for t,f in zip(fields,mr)]
    q,w=map(rational_list,(u['q'],u['w']))
    check(len(q)==len(w)>0 and min(q)>0,'pole count or sign')
    if 'G' in u: # paired poles +q and -q, strength (G +/- qw)/2
        g=rational_list(u['G'])
        check(len(g)==len(q) and all(v>=abs(t*a) for t,a,v in zip(q,w,g)),'mixed weights')
        b=R(u['b'])
        check(b!=0,'singular mixed mobility matrix')
    else:
        check(min(w)>0,'hole weights')
        g=[a*v for a,v in zip(q,w)]
        b=D0/u['cap'] if u['cap'] else R(u['b'])
        check(b>=0,'drift')
        if not b:
            check(case=='holes','zero drift only for limiting witness')
            # A finite positive drift suffices for the rounded distance bracket.
            b=R('1e-14')
    return ([r+sum(f*t*t/(1+(t*v)**2) for f,v in zip(g,q)) for t in fields],
            [t*(b+sum(a/(1+(t*v)**2) for a,v in zip(w,q))) for t in fields])

def holes_dual(u,actual=False):
    ix,iy=u['ix'],u['iy']
    coeff=rational_list(u['lam'])
    check(len(coeff)==len(ix)+len(iy) and ix and iy,'dual shape')
    check(all(type(i) is int and 0<=i<len(B) for i in ix+iy),'invalid field')
    check(len(set(ix))==len(ix) and len(set(iy))==len(iy),'duplicate index')
    check('G' not in u,'a hole dual requires a hole witness')
    ax=dict(zip(ix,coeff[:len(ix)]));ay=dict(zip(iy,coeff[len(ix):]))
    ax[ix[0]]-=sum(ax.values())  # exact cancellation of free intercept
    # Give the polynomial a tiny positive margin, not an allowed negative tolerance.
    ay[iy[0]]+=R('1e-18')
    norm=sum(map(abs,ax.values()))+sum(map(abs,ay.values()))
    beta=sum(a*B[i] for i,a in ay.items())
    obs=sum(a*X[i] for i,a in ax.items())+sum(a*Y[i] for i,a in ay.items())
    check(sum(ax.values())==0 and norm>0 and beta>0,'dual intercept/drift')
    # P/Q = sum lambda_x B^2 t/(1+B^2t^2) + lambda_y B/(1+B^2t^2)
    # In the robustness test, replace each kernel by the average at BOTH actual fields.
    P=[0]; Q=[1]
    for i in sorted(set(ix)|set(iy)):
        bs=(Bp[i],Bm[i]) if actual else (B[i],)
        for f in bs:
            pol=[1,0,f*f]
            term=[ay.get(i,0)*f/len(bs),ax.get(i,0)*f*f/len(bs)]
            P=plus(mult(P,pol),mult(Q,term))
            Q=mult(Q,pol)
    leaves,depth=positive_halfline(P)
    return norm,beta,obs,leaves,depth,ax,ay

def two_bound():
    """Every two-channel model, including opposite signs, obeys the same test.
    X_i = r+c F_i(q), Y_i/B_i = h -q (X_i-r), F_i=t_i^2/(1+q^2 t_i^2).
    """
    e=R('1.16264172')
    a,d,b=B[44],B[45],B[54]
    span=X[54]-X[0]
    gap=X[45]-X[0]
    check(min(gap,span-gap,X[54]-X[44])>2*e,'ordering')
    check((Y[44]-e)/a>(Y[54]+e)/b,'q must be positive')
    lo=(gap-2*e)/span
    hi=(gap+2*e)/span
    # Bounds on (Xhat_d-Xhat_0)/(Xhat_b-Xhat_0). The common Xhat_0
    # matters. Invert the strictly increasing ratio F_d/F_b.
    inv=lambda t:(t*b*b-d*d)/(b*b*d*d*(1-t))
    qlo=R('0.0828485217');qhi=R('.124')
    check(0<qlo*qlo<inv(lo)<inv(hi)<qhi*qhi,'pole bracket')
    # Contradiction: the required q*(F_b-F_a)/F_d times gap-2e exceeds
    # even the largest admissible Yhat_a/a-Yhat_b/b.
    hmax=(Y[44]+e)/a-(Y[54]-e)/b
    fac=(b*b-a*a)*(gap-2*e)/(d*d)
    poly=[-hmax,fac,-hmax*(a*a+b*b),fac*d*d,-hmax*a*a*b*b]
    check(poly[0]+sum(z*qlo**i for i,z in enumerate(poly[1:],1))>0,'strict endpoint')
    # Subtract a positive constant to certify strict positivity everywhere.
    poly[0]-=R('1e-12')
    leaves,depth=positive_interval(poly,qlo,qhi)
    return e,leaves,depth

def mixed_bound(u):
    # X-only test valid even if the signs of the channels are arbitrary.
    # sum_i ax_i * B_i^2/(1+v B_i^2) = P(v)/prod_{i>0}(v+1/B_i^2)
    # with P(v)=(v-q1^2)^2(v-q2^2)^2(up to a positive constant).
    ix=u['ix']
    check(len(ix)==6 and ix[0]==0 and len(set(ix))==6 and len(u['q'])==2,'mixed support size')
    t={i:-1/(B[i]**2) for i in ix[1:]}
    q=rational_list(u['q'])
    ax={i:prod((x-j*j)**2 for j in q)/prod(x-y for k,y in t.items() if i!=k) for i,x in t.items()}
    ax[0]=-sum(ax.values())
    norm=sum(map(abs,ax.values()))
    lb=-sum(a*X[i] for i,a in ax.items())/norm
    return lb,{i:a/norm for i,a in ax.items()}

def exact_pair_tests(cases,alternates,folder):
    # In this sensitivity analysis the same data are compared to the mean
    # of the predictions at B+ and -B-, without replacing them by the midpoint.
    def err(name,u):
        xp,yp=predict(name,u,Bp);xn,yn=predict(name,u,Bm)
        return max_gap([(p+n)/2 for p,n in zip(xp,xn)],[(p+n)/2 for p,n in zip(yp,yn)])
    rows=[]
    check(set(alternates)=={'holes','cap4','cap5','n1','n075','n06','n15','n2'},'pair cases')
    for name,u in alternates.items():
        check((u['cap'],u['target'])==(cases[name]['cap'],cases[name]['target']),'pair parameters')
        n,b,z,l,d,*_=holes_dual(u,actual=True)
        e=err(name,u)
        if u['target'] is None:
            lower=((D0/u['cap'] if u['cap'] else 0)*b-z)/n
            upper=e
            unit='Ohm'
        else:
            target=R(str(u['target']))
            check(e<=target,'actual-field density witness')
            lower=D0*b/(target*n+z)
            upper=D0/R(u['b'])
            unit='1e13/cm^2'
        check(0<=upper-lower<R('1e-8'),'actual-field hole bounds')
        rows.append([name,unit,lower,upper,e,d])
    # Any two-channel fit at error <=1.17 has |q|<.125 and c<2.
    e=R('1.17'); q=R('.125')
    f=lambda t:t*t/(1+q*q*t*t)
    small=min(Bp[45],Bm[45]);large=max(Bp[54],Bm[54]);zero=Bp[0]
    check((f(small)-f(zero))/(f(large)-f(zero))>(X[45]-X[0]+2*e)/(X[54]-X[0]),'actual pole')
    check((X[54]-X[0]+2*e)/(f(min(Bp[54],Bm[54]))-f(zero))<2,'actual c')
    delta=max(abs(t-s)/2 for t,s in zip(Bp,Bm))
    # |second derivatives| <= 2c and 3c, so midpoint error <= 3*delta^2.
    lo=two_bound()[0]-3*delta**2
    hi=err('two',cases['two'])
    check(R('1.16264171')<lo<=hi<R('1.16264173'),'actual two')
    rows.append(['two','Ohm',lo,hi,hi,0])
    # Recheck a small perturbation of the mixed dual on the actual fields.
    _,ax=mixed_bound(cases['mixed'])
    ax[54]=R('0.000000001'); ax[0]-=ax[54]
    P=[0];Q=[1]
    for i,w in ax.items():
        for f in (Bp[i],Bm[i]):
            pol=[1,f*f]
            P=plus(mult(P,pol),[a*w*f*f/2 for a in Q])
            Q=mult(Q,pol)
    _,depth=positive_halfline(P)
    lo=-sum(a*X[i] for i,a in ax.items())/sum(map(abs,ax.values()))
    hi=err('mixed',cases['mixed'])
    check(R('0.0977987')<lo<=hi<R('0.09779884'),'actual mixed')
    rows.append(['mixed','Ohm',lo,hi,hi,depth])
    save(folder,'actual_fields',['case','units','lower','upper','witness_error_ohm','depth'],
         [(k,u,outward(lo),outward(hi,True),err,d) for k,u,lo,hi,err,d in rows])
    print('original field-pair controls passed:',len(rows))

def controls(obj,folder):
    # Direct Drude calculation on rounded carrier parameters (no arrow matrices).
    specs={'three_holes':(['200','973','1974'],['3.835','.841','.128']),
           'three_mixed':(['-1063.75','359.01','1477.48'],['.026399','3.054038','.485190'])}
    rows=[]
    for case,(mu0,n0) in specs.items():
        mu=[R(t)/10000 for t in mu0]
        C=[abs(t)*R(n)/D0 for t,n in zip(mu,n0)]
        def forward(t):
            v=[c/(1+(t*q)**2) for c,q in zip(C,mu)]
            a=sum(v);b=sum(c*q*t for c,q in zip(v,mu))
            return a/(a*a+b*b),b/(a*a+b*b)
        x,y=zip(*(forward(t) for t in B))
        e=max_gap(x,y)
        check(e<(R('.84') if case=='three_holes' else R('.117')),'direct channel witness')
        rows.extend([[case,i,b,a,c,a-X[i],c-Y[i]] for i,(b,a,c) in enumerate(zip(B,x,y))])
        print(case,'max error',float(e))
    save(folder,'simple',['case','i','B_T','pred_X','pred_Y','res_X','res_Y'],rows)
    # Effect of scaling the entire transverse target, with longitudinal data fixed.
    n,_,z,_,_,ax,ay=holes_dual(obj['holes'])
    cy=sum(a*Y[i] for i,a in ay.items())/n
    ex=sum(map(abs,ax.values()))/n
    bound=-z/n-R('.05')*abs(cy)
    check(bound>R('.45741'),'gain control')
    save(folder,'gain',['weight_x','weight_y','transverse_dot','max_gain_offset','error_lower'],
        [[ex,1-ex,cy,'0.05',outward(bound)]])
    # Alternating field subsets. The second includes both endpoints.
    rows=[]
    for key,train in [('even',set(range(0,55,2))),('odd',set(range(1,54,2))|{0,54})]:
        u=obj[key]
        n,b,z,_,_,ax,ay=holes_dual(u)
        check(set(ax)|set(ay)<=train,'control dual used held out indices')
        x,y=predict(key,u)
        e=[max(abs(a-X[i]),abs(c-Y[i])) for i,(a,c) in enumerate(zip(x,y))]
        train_error=max(e[i] for i in train)
        test_error=max(e[i] for i in range(55) if i not in train)
        lo=D0*b/(n+z);hi=D0/R(u['b'])
        check(train_error<=1 and 0<=hi-lo<R('.000000001'),'control error')
        rows.append([key,len(train),55-len(train),outward(lo),outward(hi,True),train_error,test_error,sum(t>1 for t in e)])
    save(folder,'splits',['case','n_train','n_test','lower','upper','max_train','max_test','test_violations'],rows)

def run(certfile,folder,pairs=None):
    obj=json.loads(certfile.read_text(encoding='utf-8'))
    folder.mkdir(exist_ok=True,parents=True)
    required={'two','holes','cap4','cap5','n1','n075','n06','n15','n2','mixed','mix3','even','odd'}
    check(set(obj)==required,'missing or unrecognized case')
    rows=[];curves=[];duals=[]
    for name,u in obj.items():
        if name in ('even','odd'):continue
        if name in ('holes','cap4','cap5'):
            cap={'holes':0,'cap4':4,'cap5':5}[name]
            check(u['cap']==cap and u['target'] is None,'cap mismatch')
        if name.startswith('n'):
            e={'n1':'1','n075':'.75','n06':'.6','n15':'1.5','n2':'2'}[name]
            check(u['cap']==0 and R(str(u['target']))==R(e),'tolerance mismatch')
        x,y=predict(name,u)
        error=max_gap(x,y)
        ap,cp=predict(name,u,Bp);am,cm=predict(name,u,Bm)
        paired_err=max_gap([(a+b)/2 for a,b in zip(ap,am)],[(a+b)/2 for a,b in zip(cp,cm)])
        curves.extend([[name,i,t,X[i],Y[i],x[i],y[i],x[i]-X[i],y[i]-Y[i]] for i,t in enumerate(B)])
        units='Ohm'
        upper=error; lower=None; leaf=depth=None
        if name=='two':
            lower,leaf,depth=two_bound()
            check(upper<R('1.16264173'),'two witness')
        elif name=='mixed':
            lower,ax=mixed_bound(u)
            duals.extend([[name,'x',i,B[i],a] for i,a in ax.items()])
            check(R('0.09779882')<lower<=upper<R('0.09779883'),'mixed interval')
        elif name=='mix3':
            check(error<R('0.113625'),'three mixed witness')
        else:
            norm,beta,obs,leaf,depth,ax,ay=holes_dual(u)
            for k,z in [('x',ax),('y',ay)]:
                duals.extend([[name,k,i,B[i],a/norm] for i,a in z.items()])
            if u['target'] is None:
                drift=D0/u['cap'] if u['cap'] else 0
                lower=(beta*drift-obs)/norm
                check(upper-lower<R('1e-11'),'hole interval')
            else:
                e=R(str(u['target']))
                check(error<=e,'density feasible '+name)
                units='1e13/cm^2'
                lower=D0*beta/(e*norm+obs)
                upper=D0/R(u['b'])
                check(upper-lower<R('1e-8'),'density interval')
        if lower is not None:check(0<lower<=upper,'ordered bounds')
        rows.append([name,units,lower,upper,error,paired_err,leaf,depth])
        print(f'{name:6s}', 'upper only' if lower is None else f'{float(lower):.12f}',f'{float(upper):.12f}',units,'degree test depth',depth)
    save(folder,'brackets',['model','units','lower','upper','witness_max_error_ohm','original_field_pair_error_ohm','leaves','depth'],
         [(k,u,outward(lo),outward(hi,True),e,p,l,d) for k,u,lo,hi,e,p,l,d in rows])
    save(folder,'curves',['model','i','B_T','X_ohm','Y_ohm','pred_X','pred_Y','res_X','res_Y'],curves)
    save(folder,'dual',['model','component','i','B_T','lambda_normalized'],duals)
    save(folder,'paired',['i','B_T','X_ohm','Y_ohm','B_positive','minus_B_negative'],[[i,*t] for i,t in enumerate(zip(B,X,Y,Bp,Bm))])
    if pairs:
        exact_pair_tests(obj,json.loads(pairs.read_text(encoding='utf-8')),folder)
    controls(obj,folder)
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cert',type=Path,default=base/'certificates.json')
    p.add_argument('--pairs',type=Path,default=base/'certificates_pairs.json')
    p.add_argument('--out',type=Path,default=base/'checked')
    args=p.parse_args()
    run(args.cert,args.out,args.pairs)
