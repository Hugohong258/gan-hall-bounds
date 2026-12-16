"""Two disjoint three-field inequalities and an angular magnetoresistance test."""
from geometry import *
def triple(j,i,l):
    p=Problem(mid=i,last=l)
    a,b=p.a,p.b
    # X(B_j) >= X(0) gives an upper bound for the true zero-field sheet.
    p.r=X[j]+p.dx
    p.A=(X[i]-p.dx)**2-p.r**2
    p.C=(X[l]+p.dx)**2-p.r**2
    check(X[l]-X[i]>2*p.dx and X[i]-X[j]>2*p.dx,'ordering')
    # Concavity in F gives a bound on (F_a - F_j)/(F_b - F_j).
    rho=(X[i]-X[j]+2*p.dx)/(X[l]-X[j])
    K=(a**2-B[j]**2)/(b**2-B[j]**2)
    p.zmax=(rho-K)/(K*b*b-rho*a*a)
    check(p.R(0)<p.A/p.C and 0<p.zmax,'domain')
    z=p.root()
    P=p.H2(z)
    k=(p.A-P)/(2*p.r*P.sqrt())
    check(k.lo>1,'isotropy could not be excluded')
    g=(k+(k**2-1).sqrt())**2
    return [j,i,l,outward(g.lo,False,9),outward(z.lo,False,12)]
def run():
    folder=base/'checked';folder.mkdir(exist_ok=True)
    triples=[triple(*t) for t in [(0,44,54),(0,45,54),(1,44,53)]]
    check(set(triples[1][:3]).isdisjoint(triples[2][:3]),'overlap')
    save(folder,'disjoint',['low','mid','high','Gamma_at_least','crossing_z_lower'],triples)
    p=Problem();G=p.vdp()[0];T=interval(((X[-1]-p.dx)/p.r)**2)
    spread=(G-1)*2*(T-1)/(G+1+((G-1)**2+4*G*T).sqrt())
    check(spread.lo>R('.0861'),'angular test')
    save(folder,'coarse_spread',['min_fractional_spread_lower_bound','last_field'],[[outward(spread.lo,False,10),B[-1]]])
    print(triples,'angular lower bound',float(spread.lo))
if __name__=='__main__':run()
