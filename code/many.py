"""Any number of independent anisotropic holes. No floating-point decisions.

Density unit 1e13 cm^-2. Each certificate is printed in the supplement.
Search is dispensable. For the first test the common gains, shared field
within each pair, and both independent readout errors are explicit.
"""
from itertools import product
from math import comb,lcm
from record_check import bar
from density import Q,E,need,save,numbers,dec
from oracle import times,add,halves,bernstein

UNIT=E*10**17
B,X,Y=bar(2)
tests=[
# isotropic aggregate, calibrated, k, bound, distinguished index, signed weights
(False,False,'1.30','4.770',7,'1.32097 0 -4.38423 4.75828'),
(False,True, '1.20','4.740',4,'.28656 0 -2.24489 3.62472'),
(True, True, '1.30','4.715',3,'.58619 -.21853 -2.42120 4.03565')]
cond_tests=[
# k, weights on a and H, lower bounds for the four separate terms
('1.470','-2471.66 3488.95 0 1777.77','-769.03 6739.31 0 -6958.39',
'-12.1275 22.8896 0 -6.0460'),
('1.525','-2045.26 4503.95 -2849.49 3030.11','-549.62 3123.98 3336.36 -6746.55',
'-9.9956 22.4791 -6.2673 -1.6131')]

def prods(seq):
    p=[1]
    for a in seq:p=times(p,a)
    return p

def summax(D,sets):
    """Prove D > sum_i max_j N_ij after clearing positive denominators.
    All alternatives have a common degree and common positive scale.
    """
    d=len(D)-1
    rows=[D]+[a for group in sets for a in group]
    need(all(len(row)<=d+1 for row in rows),'degrees')
    a=[[Q(v)/comb(d,k) for k,v in enumerate(row+[0]*(d+1-len(row)))] for row in rows]
    z=lcm(*(v.denominator for r in a for v in r))
    a=[[int(z*v) for v in row] for row in a]
    spans=[]
    off=1
    for group in sets:
        spans.append(slice(off,off+len(group)))
        off+=len(group)
    todo=[(a,0)]
    count=depth=0
    while todo:
        arr,j=todo.pop()
        if all(v>sum(max(p[i] for p in arr[r]) for r in spans) for i,v in enumerate(arr[0])):
            count+=1
            depth=max(j,depth)
            continue
        need(j<33,'joint rational bound')
        todo.extend((tuple(side),j+1) for side in zip(*(halves(r) for r in arr)))
    return count,depth

def reading(iso,cal,k,lower,index,m):
    k=Q(k);lower=Q(lower)
    weights=dict(zip([1,3,4,7],numbers(m)))
    ids=[i for i in weights if weights[i] or index==i]
    need(len(weights)==4 and index in ids and k>=1,'inputs')
    ex,ey,d,sx,gy=numbers('1.10 1.20 .02 .05 .02' if cal else '1 1 0 0 0')
    params=[Q(1),(k+1/k)/2] if iso else [1/k,k]
    count=depth=0
    # Homogeneous Bernstein controls of degree 2 in the uncertain field.
    # Use the same control for the numerator and denominator.
    absc={i:[(B[i]+j*d,(B[i]+j*d)**2-(1-j*j)*d*d)
             for j in ([-1,0,1] if d else [0])] for i in ids}
    den={(i,j):[1,0,v] for i in ids for j,(u,v) in enumerate(absc[i])}
    need(min(r[-1] for r in den.values())>0,'positive controls')
    full=prods(den.values())
    part={t:prods(v for key,v in den.items() if key!=t) for t in den}
    for xi,dx,dy in product(params,sorted({-sx,sx}),sorted({-gy,gy})):
        eta=xi if iso else k+1/k-xi
        groups=[]
        for i in ids:
            m=weights[i]
            a=int(i==index)
            choices=[]
            for j,(u,v) in enumerate(absc[i]):
                for rx,ry in product([-ex,ex],[-ey,ey]):
                    x=X[i]*(1+dx)+rx;y=Y[i]*(1+dy)+ry
                    need(min(x,y)>0,'positive readings')
                    poly=[0,UNIT*lower*(a*x*eta+m*y*xi),UNIT*lower*u*(a*y-m*x)]
                    choices.append(times(poly,part[i,j]))
            groups.append(choices)
        c,h=summax(full,groups)
        count+=c
        depth=max(depth,h)
    return ['isotropic' if iso else 'any','calibrated' if cal else 'nominal',
            dec(k,3),dec(k*k,6),dec(lower,5),count,depth]

def quadratic(a,z,x):
    # min_{|u-x|<=1} a*u-z*u^2
    values=[x-1,x+1]
    if z<0 and abs(a/(2*z)-x)<=1:values.append(a/(2*z))
    return min(a*u-z*u*u for u in values)

def conductivity(k,wa,wh,floors):
    k=Q(k)
    ids=[0,3,4,7]
    a,h,b=map(numbers,(wa,wh,floors))
    need(len(a)==len(h)==len(b)==4,'conductivity weights')
    for i,r,s,z in zip(ids,a,h,b):
        need(quadratic(r,z,X[i])+quadratic(s,z,Y[i])>=0,
             'minimum over the independent resistance intervals, '+str(i))
    den={i:[1,0,B[i]**2] for i in ids}
    count=depth=0
    for t in [Q(1),(k+1/k)/2]:
        D=prods(den.values())
        for i,r,s in zip(ids,a,h):
            block=prods(v for j,v in den.items() if j!=i)
            D=add(D,times(block,[0,UNIT*r*t,UNIT*s*B[i]]),-1)
        todo=[(bernstein(D),0)]
        while todo:
            row,j=todo.pop()
            if min(row)>0:
                count+=1
                depth=max(depth,j)
                continue
            need(j<32,'conductivity dual')
            todo.extend((r,j+1) for r in halves(row))
    return ['isotropic','nominal',dec(k,3),dec(k*k,6),dec(sum(b),5),count,depth]

def sheet(n,nu,k,b):
    # The direct inverse of the channel resistance, in SI units.
    h=1/(UNIT*n)
    a=h/(nu*k);d=h*k/nu;t=b*h
    return (d/(a*d+t*t),a/(a*d+t*t),t/(a*d+t*t))

def example(label,values):
    n,nf,us,uf,k=numbers(values)
    need(n>nf>0 and us>0 and uf>0 and k>1,'positive tensors')
    out=[]
    peak=Q(0)
    for b,x,y in zip(B,X,Y):
        channels=[((n-nf)/2,us,k),((n-nf)/2,us,1/k),(nf,uf,Q(1))]
        a,c,h=map(sum,zip(*(sheet(*args,b) for args in channels)))
        need(a==c and h>0,'isotropy and carrier sign')
        need(a==UNIT*((n-nf)*us*(k+1/k)/(2*(1+(us*b)**2))+nf*uf/(1+(uf*b)**2)),
             'direct and averaged')
        xt=c/(a*c+h*h);yt=h/(a*c+h*h)
        peak=max(peak,abs(xt-x),abs(yt-y))
        out.append([label,dec(n,3),dec(nf,6),dec(k*k,9),dec(b,2),
                    dec(xt),dec(yt),dec(xt-x),dec(yt-y)])
    need(peak<(Q('.93') if label=='reference' else 1),'three independent holes')
    return out

def run():
    a=[reading(*case) for case in tests]+[conductivity(*case) for case in cond_tests]
    save('many_bounds','aggregate allowance k condition_cap density_lower_1e13 leaves depth',a)
    rows=[]
    for lab,data in [
        ('reference','4.6 .38582 .047464 .21374 1.54584'),
        ('central','4.6 .378632 .047629 .216194 1.539'),
        ('upper','4.71 .394659 .046537 .213782 1.499')]:
        rows+=example(lab,data)
    save('many_examples','example total fast condition B_T X_ohm Y_ohm dX_ohm dY_ohm',rows)
    print('independent tensor inequalities',a)
    print('three-channel maximum discrepancies',
          [max(abs(float(r[j])) for r in rows[i:i+8] for j in (-1,-2)) for i in range(0,len(rows),8)])
if __name__=='__main__':run()
