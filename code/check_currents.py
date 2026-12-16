"""Exact checks of the two-field identity with coupled partial currents.
No complex floating-point arithmetic or conductivity eigensolver is used.
"""
from random import Random
from density import Q, need, save

def solve(mat, rhs):
    # Gauss--Jordan elimination over the rationals
    a=[list(map(Q,row))+[value] for row,value in zip(mat,rhs)]
    for k in range(len(rhs)):
        j=next(i for i in range(k,len(rhs)) if a[i][k])
        a[j],a[k]=a[k],a[j]
        a[k]=[z/a[k][k] for z in a[k]]
        for i in range(len(rhs)):
            if i==k or not a[i][k]: continue
            a[i]=[v-a[i][k]*w for v,w in zip(a[i],a[k])]
    return [r[-1] for r in a]

def product(x,M,y):
    return sum(a*b*c for a,row in zip(x,M) for b,c in zip(row,y))

def direct(H,A,B):
    # For a real unit applied electric field, find the real and imaginary
    # partial currents. Then normalize their complex sum to a unit current.
    n=len(A)
    M=[u+[-B*w for w in v] for u,v in zip(A,H)]+[
       [B*w for w in v]+u for u,v in zip(A,H)]
    z=solve(M,[1]*n+[0]*n)
    U,V=z[:n],z[n:]
    a,b=sum(U),sum(V)
    X,Y=a/(a*a+b*b),-b/(a*a+b*b)
    x=[X*u-Y*v for u,v in zip(U,V)]
    y=[X*v+Y*u for u,v in zip(U,V)]
    need(sum(x)==1 and not sum(y),'unit current')
    need(product(x,A,x)+product(y,A,y)==X,'dissipation')
    need(product(x,H,x)+product(y,H,y)==Y/B,'Hall coefficient')
    return x,y,X,Y

def main():
    rand=Random(1098743)
    def positive(n):
        # Diagonal resistance plus a positive-semidefinite, generally
        # nondiagonal coupling term.
        G=[[rand.randint(-4,4) for _ in range(n)] for __ in range(n)]
        return [[sum(u*v for u,v in zip(row,col))+
                 (rand.randint(12,120) if i==j else 0) for j,col in enumerate(G)]
                for i,row in enumerate(G)]
    checks=[]
    for n in range(1,6):
        for variable in (0,1):
            count=imp=number=0
            for _ in range(12):
                h=[Q(rand.randint(6,50)) for k in range(n)]
                H=[[q*(i==j) for j in range(n)] for i,q in enumerate(h)]
                A=positive(n)
                G=positive(n) if variable else A
                M=[[v-u for u,v in zip(a,g)] for a,g in zip(A,G)]
                b=1/sum(1/x for x in h)
                p=Q(rand.randint(1,9),4)
                c=p+Q(rand.randint(2,31),4)
                u,v,x,y=direct(H,A,p)
                r,s,z,w=direct(H,G,c)
                a=product(u,M,r)+product(v,M,s)
                d=product(u,M,s)-product(v,M,r)
                need(product(u,H,r)+product(v,H,s)==(w+y-d)/(c+p),'real cross term')
                need(product(u,H,s)-product(v,H,r)==(x-z+a)/(c+p),'imaginary cross term')
                if not variable:
                    need(y/p>=w/c>=b and z>=x,'monotonicity')
                for t in (0,p,c,(c+p)/2,c+2):
                    # Center w_p j_p + w_c j_c at the high-field partition.
                    re=[(-p*k-t*l+c*m+t*aa)/(c-p)-b/j
                        for k,l,m,aa,j in zip(u,v,r,s,h)]
                    im=[(t*k-p*l-t*m+c*aa)/(c-p) for k,l,m,aa in zip(u,v,r,s)]
                    gap=product(re,H,re)+product(im,H,im)
                    lhs=(c*c-t*t)*w/c+(t*t-p*p)*y/p-2*t*(z-x)-(c*c-p*p)*b
                    corr=2*t*a+2*(p*c+t*t)*d/(c-p)
                    need(lhs+corr==(c*c-p*p)*gap and gap>=0,'current identity')
                    if n==1:need(gap==0,'single mode equality')
                    if not variable:need(lhs>=0 and corr==0,'constant matrix')
                    imp+=int(lhs<0)
                    number+=1
                count+=1
            checks.append([n,variable,count,number,imp])
    need(sum(r[-1] for r in checks)>0,'varying models must exercise negative cases')
    save('current_checks','channels varying pairs exact_identities negative_without_correction',checks)
    print('PASS',sum(r[2] for r in checks),'coupled pairs,',
          sum(r[3] for r in checks),'exact identities.')

if __name__=='__main__':
    main()
