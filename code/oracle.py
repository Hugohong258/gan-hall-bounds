"""Certified in-sample RMS floors on the grids used for *testing*.
An oracle fit may inspect the whole test set, regardless of training.
For fixed z=q^2 the two projections are linear least squares. Cauchy--
Binet gives positive denominators for the profiled errors. A Bernstein
subdivision proves an error floor simultaneously for every z>=0 and
every allowed asymptotic Hall slope b. Standard library only.
"""
from math import comb,lcm
from itertools import combinations
from fractions import Fraction as Q
from density import save, need, read, CONV, diagonal, direct, errors, dec
from bar_grid import withheld
from current_bound import downroot

def add(a,b,scale=1):
    n=max(len(a),len(b))
    out=a+[0]*(n-len(a))
    for i,x in enumerate(b):
        out[i]+=x*scale
    return out

def times(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c

def square(a):
    return times(a,a)

def bernstein(poly):
    # z=u/(1-u), multiplied through by (1-u)^degree.
    # Express the Bernstein coefficients as integers on a single
    # positive scale. This scale is local to one sign test.
    a=poly[:]
    while len(a)>1 and not a[-1]:
        a.pop()
    t=[Q(c)/comb(len(a)-1,k) for k,c in enumerate(a)]
    scale=lcm(*(x.denominator for x in t))
    return [int(x*scale) for x in t]

def halves(a):
    # Exact de Casteljau at 1/2 using a common 2^degree scaling.
    left,right=[],[]
    while a:
        left.append(a[0]<<(len(a)-1))
        right.append(a[-1]<<(len(a)-1))
        a=[x+y for x,y in zip(a,a[1:])]
    return left,right[::-1]

def verify(A,L,C):
    # Require A+2 s L+s^2 C>0 on the entire quadrant, with s=z(b-b0).
    # C is a sum of positive terms, see profile(). Either L>=0, or the
    # unconstrained quadratic already has a strictly positive minimum.
    gram=add(times(A,C),square(L),-1)
    need(min(C)>0,'positive quadratic coefficient')
    todo=[(bernstein(A),bernstein(L),bernstein(gram),0)]
    leaves=depth=0
    while todo:
        a,l,g,k=todo.pop()
        if min(a)>0 and (min(l)>=0 or min(g)>0):
            leaves+=1
            depth=max(k,depth)
            continue
        need(k<48,'RMS inequality not proved')
        for x,y,t in zip(halves(a),halves(l),halves(g)):
            todo.append((x,y,t,k+1))
    return leaves,depth

def profile(data):
    B,X,Y=data
    n=len(B)
    x=[b*b for b in B]
    d=[[1,k] for k in x]
    d2=[square(y) for y in d]
    def product_excluding(*indices):
        a=[1]
        for i,t in enumerate(d2):
            if i not in indices:
                a=times(a,t)
        return a
    dx,dy,nx,n0,n1,n2=([0] for _ in range(6))
    for i in range(n):
        dy=add(dy,product_excluding(i),x[i])
    for i,j in combinations(range(n),2):
        w=product_excluding(i,j)
        dx=add(dx,w,(x[j]-x[i])**2)
        # The projected residual uses (Y_i-b B_i)B_j d_i
        #                         - (Y_j-b B_j)B_i d_j.
        v=[Y[i]*B[j]-Y[j]*B[i],Y[i]*B[j]*x[i]-Y[j]*B[i]*x[j]]
        k=B[i]*B[j]*(x[j]-x[i])
        n0=add(n0,times(square(v),w))
        n1=add(n1,times(v,w),k)
        n2=add(n2,w,k*k)
    for i,j,k in combinations(range(n),3):
        v=[(X[j]-X[i])*(x[k]-x[i])*d[j][a]-
           (X[k]-X[i])*(x[j]-x[i])*d[k][a] for a in (0,1)]
        nx=add(nx,times(square(v),product_excluding(i,j,k)))
    # SSE times dx*dy is P+2(bz)Q+(bz)^2 U.
    D=times(dx,dy)
    P=add(times(nx,dy),times(n0,dx))
    L=times(n1,dx)
    C=times(n2,dx)
    need(min(D)>0,'projection denominators')
    return P,L,C,D

def lower_bound(poly,b0,limit,n):
    P,L,C,D=poly
    A=add(P,D,-2*n*limit**2)
    A=add(add(A,[0]+L,2*b0),[0,0]+C,b0*b0)
    LL=add(L,[0]+C,b0)
    return verify(A,LL,C)

def upper_example(data,z,b0,limit,large):
    # Exact normal equations at a nearby rational z. Supply actual
    # positive two-hole tensors with the prescribed sum, not only a
    # least-squares curve with four unrestricted coefficients.
    B,X,Y=data
    n=len(B)
    dot=lambda u,v:sum(i*j for i,j in zip(u,v))
    F=[b*b/(1+z*b*b) for b in B]
    v=[b/(1+z*b*b) for b in B]
    C=(n*dot(F,X)-sum(F)*sum(X))/(n*dot(F,F)-sum(F)**2)
    R=(sum(X)-C*sum(F))/n
    b=b0 or ((dot(B,Y)*dot(v,v)-dot(B,v)*dot(Y,v))/
             (dot(B,B)*dot(v,v)-dot(B,v)**2))
    delta=(dot(v,Y)-b*dot(v,B))/dot(v,v)
    model=R,C,b+delta,z,b
    f1={Q(961):Q(166),Q(987):Q(168),Q(1013):Q(170),
        Q('1036.35'):Q('176.4')}.get(large,Q(166))
    f2=CONV/b-f1
    phys=diagonal(model,f1,f2)
    a=errors(data,model)
    d=direct(data,phys)
    need(max(abs(x-y) for x,y in zip(a,d))<Q('1e-9'),'physical realization')
    sse=0
    for field,x,y in zip(*data):
        e=direct(([field],[x],[y]),phys)
        sse+=e[0]**2+e[1]**2
    need(sse<2*n*limit**2,'upper witness misses its bound')
    return [dec(k,11) for k in [f1,f2,*model,*phys]]

# Values found by ordinary searches are only inputs to exact checks.
# The first number in each cell is a lower bound. Add 0.000001 ohm
# for the upper solution. The other number is the trial z for it.
CASES={
 '20K_suffix':[
  '.821342 .0342294274','.545668 .0271447126','.336556 .0221841021',
  '.190584 .0189593729','.039038 .0152194838'],
 '3K_suffix':[
  '1.019141 .0434631874','.709402 .0352635291','.463137 .0293926825',
  '.284262 .0254710567','.058775 .0200541676'],
 '3K_extra':[
  '.919830 .0346654102','.652313 .0304723721','.432144 .0269619756',
  '.267659 .0243383069','.055258 .0203178209']}
MAXIMA=['961','987','1013','1036.35','0']

def run():
    out=[]
    for key,cases in CASES.items():
        data=withheld() if key=='3K_extra' else tuple(x[2:] for x in read(int(key.split('K')[0])))
        n=len(data[0])
        poly=profile(data)
        for upper,case in zip(MAXIMA,cases):
            largest=Q(upper)
            b0=CONV/largest if largest else Q(0)
            a,z=map(Q,case.split())
            leaves,depth=lower_bound(poly,b0,a,n)
            e=a+Q(1,10**6)
            sample=upper_example(data,z,b0,e,largest)
            # Two-field lower bound for arbitrary isotropic populations,
            # including a constant symmetric dissipation coupling.
            any_number=''
            if n==6 and b0:
                p,c,t=Q(3),Q(9),Q(7)
                B,X,Y=data
                need(B[0]==p and B[-1]==c,'two-field anchors')
                weight=[2*t,-2*t,t*t/p-p,c-t*t/c]
                deficit=(c*c-p*p)*b0-sum(k*v for k,v in
                              zip(weight,[X[0],X[-1],Y[0],Y[-1]]))
                any_number=dec(downroot(max(deficit,0)**2/(2*n*sum(v*v for v in weight))),10)
            out.append([key,upper if largest else 'free',n,dec(a,6),dec(e,6),leaves,depth,
                        any_number,*sample])
        print('PASS',key,len(cases),'floors and direct realizations')
    save('oracle','set cap_T n lower_ohm upper_ohm leaves depth all_scalar_lower '
         'f1 f2 R C h z b A1x A1y h1 A2x A2y h2',out)

if __name__=='__main__':
    run()
