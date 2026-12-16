"""Isotropic limit and source-equation audit. Standard library, no optimizer.

Dill et al., J. Appl. Phys. 137, 025702 (2025), Eq. (9), and 139, 249901
(2026), corrected Eq. (6), Eqs. (7b) and (8). Conductances are positive.
Mobilities carry the Hall sign. See the Zenodo v1 derivation, pp. 2-5.
"""
import json
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from certify import B, X, Y, Bp, Bm, base, save, check, predict, max_gap

def drude(a,b,u,v,t):
    """Invert the sum of the individual conductivities without a polynomial fit."""
    e=a/(1+(u*t)**2)
    f=b/(1+(v*t)**2)
    xx=e+f
    xy=t*(e*u+f*v)
    norm=xx**2+xy**2
    return xx/norm,xy/norm

def eq6(a,b,u,v,t):
    """Corrected common denominator with the exchanged mobility in each square."""
    i=1+(u*t)**2
    j=1+(v*t)**2
    den=a*a*j+2*a*b*(1+u*v*t*t)+b*b*i
    return (a*j+b*i)/den,t*(a*u*j+b*v*i)/den

def coeff(a,b,u,v):
    s=a+b
    return 1/s,(a*u+b*v)/s**2,a*b*(u-v)**2/s**3,(a*v+b*u)/s

def eq9(r,h,c,q,t):
    x=c*t*t/(1+(q*t)**2)
    return r+x,t*(h-q*x)

def series(a,b,u,v):
    """Check powers in the low-field expansion and both charge cases."""
    r,h,c,q=coeff(a,b,u,v)
    # Signed sheet charges n_j q_j. The unit of elementary charge cancels.
    s=a+b
    z1,z2=a/u,b/v
    check(h==(z1*u**2+z2*v**2)/s**2,'Hall slope')
    k=z1*z2*(u-v)**2
    check(c*q==k*(u*v)**2*(z1+z2)/s**4,'cubic')
    check(c*q**3==k*(u*v)**4*(z1+z2)**3/s**6,'quintic')
    # The normalized alpha expression divides by powers of h. At h=0
    # the unnormalized coefficients above are regular and suffice.
    if not h:return 0
    beta=abs(z2)/(abs(z1)+abs(z2))
    gamma=v/u
    for j in range(2,13):
        numerator=beta*(1-beta)*(gamma-1)**2*gamma**(j-1)
        if z1*z2>0:
            alpha=numerator/(1+beta*(gamma**2-1))**j
        else:
            alpha=(-1)**(j-1)*numerator*(1-2*beta)**(j-2)/(beta*(gamma**2+1)-1)**j
        check(c*q**(j-2)==h**j*alpha/r**(j-1),'coefficient '+str(j))
    return 11

def exact_cases():
    fields=[-t for t in reversed(Bm[1:])]+list(Bp)+list(B)
    check(len(fields)==164,'field audit count')
    rows=[]
    for name,a,b,u,v in [
        ('holes',3,7,31,143),('electrons',7,3,-143,-31),
        ('mixed_pos',5,2,120,-35),('mixed_neg',2,5,35,-120),
        ('equal_mobility',3,4,60,60),('compensated_density',2,5,40,-100),
        ('zero_hall_slope',2,5,100,-40),('fully_balanced',5,5,80,-80)]:
        a,b,u,v=Q(a,3000),Q(b,3000),Q(u,1000),Q(v,1000)
        r,h,c,q=coeff(a,b,u,v)
        n=series(a,b,u,v)
        for t in fields:
            check(drude(a,b,u,v,t)==eq6(a,b,u,v,t)==eq9(r,h,c,q,t),name)
        rows.append([name,len(fields),n,'0','exact rational'])
    return rows

def reconstruct(values):
    """Obtain physical mobilities from the 2 by 2 arrow matrix in Sec. S1."""
    r,h,c,q=(Decimal(values[k]) for k in ('r','h','c','q'))
    g=h/r
    disc=((g-q)**2+4*c/r).sqrt()
    u,v=(g+q-disc)/2,(g+q+disc)/2
    a,b=(v-g)/(r*disc),(g-u)/(r*disc)
    check(min(a,b,u,v)>0,'minimax witness is not a pair of holes')
    return a,b,u,v

def as_dec(x):
    return Decimal(x.numerator)/Decimal(x.denominator)

def minimax():
    data=json.loads((base/'certificates.json').read_text(encoding='utf-8'))['two']
    x,y=predict('two',data)
    check(Q('1.16264172')<max_gap(x,y)<Q('1.16264173'),'two-channel peak')
    with localcontext() as ctx:
        ctx.prec=80
        a,b,u,v=reconstruct(data)
        err=Decimal(0)
        for t,i,j in zip(B,x,y):
            for method in (drude,eq6):
                xx,yy=method(a,b,u,v,as_dec(t))
                err=max(err,abs(xx-as_dec(i)),abs(yy-as_dec(j)))
        check(err<Decimal('1e-70'),'physical forward evaluation')
    return ['minimax',len(B),'','<1e-70','80-digit decimal']

if __name__=='__main__':
    rows=exact_cases()+[minimax()]
    target=base/'checked'
    target.mkdir(exist_ok=True)
    save(target,'isotropic_audit',['case','field_evaluations','normalized_coefficients_checked',
           'max_discrepancy_ohm','arithmetic'],rows)
    print('Isotropic audit passed:',sum(t[1] for t in rows[:-1]),'exact field cases,',
          sum(t[2] for t in rows[:-1]),'normalized coefficients, 55 minimax field evaluations.')
