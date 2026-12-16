"""Sharp minimum range of fractional magnetoresistance at every 0 < B <= B54.
No grid is used in the proof. Polynomial signs are checked exactly in the
Bernstein basis, allowing the bisection interval to overlap the two regimes.
"""
from geometry import Problem,interval,I,R,check,base,outward,B,X
from certify import plus,mult,power,positive_interval,save
def scale(a,x):return [v*x for v in a]
def sub(a,b):return plus(a,scale(b,-1))
def der(a):return [v*i for i,v in enumerate(a) if i]
def identities(p):
    a,c,A,C,r,D=p.a,p.b,p.A,p.C,p.r,p.D
    z=p.root()
    left=p.z(A/C);right=p.zmax
    check(0<left<z.lo<=z.hi<right,'order')
    # P^2 <= H^2(z*) < (Xa - tolerance - r_max)^2,
    # so the discriminant is monotone in the replaced measurements.
    K=a*a/(c*c-a*a)
    U=[1,a*a];V=[1,c*c]
    def numG():
        return scale(mult(V,sub(scale(V,C*a*a/(c*c)),scale(U,A))),K)
    def g(v,t):
        # t^2 * g(v/t) for g(u)=(A-u)^2-4 r^2 u
        return sub(power(sub(scale(t,A),v),2),scale(mult(v,t),4*r*r))
    eL=g(numG(),U)
    eR=mult(g(scale(power(V,2),D*D*K*K),[0,1]),power(U,2))
    den=mult([0,0,1],power(V,2))
    # eR/den = g(H^2)*(1+a^2 z)^2/(1+c^2 z)^2
    f=sub(mult(der(eR),den),mult(eR,der(den)))
    minussecond=sub(scale(mult(f,der(den)),2),mult(der(f),den))
    L=positive_interval(scale(der(eL),-1),left,z.hi)
    Q=positive_interval(minussecond,z.lo,right)
    def disc(t):return (A-t)**2-4*r*r*t
    def rhs(v):return disc(p.H2(v))*((1+a*a*v)/(1+c*c*v))**2
    check(interval(rhs(right)).lo>rhs(z).hi,'endpoint minimum')
    check(p.H2(z).hi<(X[p.mid]-p.dx-r)**2,'positive discriminant')
    check(disc(p.H2(z)).lo>0,'enclosure')
    # Sanity check the cleared rational forms at several rational arguments.
    val=lambda u,x:sum(y*x**i for i,y in enumerate(u))
    for x in [left,z.lo,z.hi,right]:
        check(val(eL,x)==disc(p.S(x)*(C*p.R(x)-A))*(1+a*a*x)**2,'left identity')
        check(val(eR,x)==rhs(x)*val(den,x),'right identity')
    d=disc(p.H2(z)).sqrt()/r**2
    def angular(field):
        return d*(field/a)**2*((1+a*a*z)/(1+field**2*z))
    return angular,L,Q
def run():
    folder=base/'checked';folder.mkdir(exist_ok=True)
    p=Problem()
    f,L,Q=identities(p)
    print('Bernstein checks (leaves, depth)',L,Q)
    rows=[]
    for k,v in [*(('observation_'+str(i),v) for i,v in enumerate(B)),('one',R(1)),('three',R(3)),('five',R(5))]:
        delta=f(v)*100
        rows.append([k,v,outward(delta.lo,False,10),outward(delta.hi,True,10),
                    outward(3*delta.lo/4,False,10),outward(3*delta.hi/4,True,10)])
    save(folder,'angular',['field_id','B_T','spread_pp_lower','spread_pp_upper','three_pp_lower','three_pp_upper'],rows)
    fixed=[]
    for tag,fld in [('one',R(1)),('three',R(3)),('five',R(5)),('observation_54',p.b)]:
        for K in ['1','1.1','1.2','1.25','1.5','2','3','4','10','100']:
            c=3/(R(K)+3);delta=f(fld)*100*c
            fixed.append([tag,fld,K,str(c),outward(delta.lo,False,10),outward(delta.hi,True,10)])
    save(folder,'fixed',['field_id','B_T','K0','fraction','spread_pp_lower','spread_pp_upper'],fixed)
    print('Full field, one, three, five T')
    for row in rows[54:]:print(*row)
    check(R('8.96315205')<f(p.b).lo*100<f(p.b).hi*100<R('8.96315206'),'nominal spread')
if __name__=='__main__':run()
