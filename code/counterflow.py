"""Coupled Hall sheets. All matrix and endpoint tests are rational.
Direct solves below use physical currents (j1,j2). The competing
calculation uses a total current and an independent counterflow.
"""
from random import Random
from density import Q,OUT,save,need,numbers,CONV,DENS,z_limit,rows
from record_check import bar
from bar_direction import round_bound,sqrt_upper

def mat(a,b,c,d):
    return [[a,b],[c,d]]
def trans(a):
    return [list(x) for x in zip(*a)]
def times(x,a):
    return [[v*x for v in row] for row in a]
def plus(a,b,t=1):
    return [[x+t*y for x,y in zip(r,s)] for r,s in zip(a,b)]
def product(a,*args):
    for b in args:
        a=[[sum(i*j for i,j in zip(r,s)) for s in zip(*b)] for r in a]
    return a
def block(a,b,c,d):
    return [r+s for r,s in zip(a+c,b+d)]
def det(a):
    return a[0][0]*a[1][1]-a[0][1]*a[1][0]
def inv(a):
    n=len(a)
    c=[[Q(v) for v in a[i]]+[Q(i==j) for j in range(n)] for i in range(n)]
    for k in range(n):
        # Every matrix inverted here has strictly positive symmetric part.
        need(c[k][k]>0,'pivot')
        c[k]=[v/c[k][k] for v in c[k]]
        for j in range(n):
            if k!=j:c[j]=[x-c[j][k]*y for x,y in zip(c[j],c[k])]
    return [r[n:] for r in c]
def pos(a,strict=True):
    return (a==trans(a) and (min(a[0][0],a[1][1],det(a))>0 if strict
                             else min(a[0][0],a[1][1],det(a))>=0))

I=mat(1,0,0,1)
J=mat(0,-1,1,0)
O=times(0,I)
S=I+I
def physical(D,h,k,B):
    # Both populations experience the same electric field. Invert
    # the original four-current equations, then invert the resulting
    # two-terminal matrix of conductivities.
    W=block(times(h,J),O,O,times(k,J))
    return inv(product(trans(S),inv(plus(D,W,B)),S))

def relative(A1,A2,Qd,h,k):
    t=k/(h+k)
    return block(plus(A1,Qd,(1-t)**2),times(-t*(1-t),Qd),
                 times(-t*(1-t),Qd),plus(A2,Qd,t*t))

def coeff(D,h,k):
    H=h+k
    t=k/H
    U=times(t,I)+times(1-t,I)
    V=I+times(-1,I)
    M=product(trans(U),D,U)
    L=product(trans(U),D,V)
    A=product(trans(V),D,V)
    W=product(L,inv(A),trans(L))
    R=plus(M,W,-1)
    z=H**2/det(A)
    dlt=H*det(L)/det(A)
    C=times(z,W)
    need(pos(R) and pos(A) and pos(C,False),'Schur parts')
    need(det(C)==z*dlt**2,'determinant identity')
    return R,C,h*k/H,z,dlt
def response(v,B):
    R,C,b,z,dlt=v
    den=1+z*B**2
    return plus(plus(R,C,B**2/den),J,B*(b+dlt/den))

def random_audit():
    rng=Random(941320)
    def pd(n):
        a=[[Q(rng.randint(-7,7)) for _ in range(n)] for _ in range(n)]
        w=product(a,trans(a))
        for j in range(n):w[j][j]+=1
        return w
    both=0
    for n in range(200):
        h,k=Q(rng.randint(1,40),3),Q(rng.randint(1,40),4)
        t=k/(h+k)
        if n<100:
            D=pd(4)
        else:
            a,c,q=pd(2),pd(2),pd(2)
            if n%4==1:q=mat(4,6,6,9) # rank one
            if n%4==2:q=O
            D=relative(a,c,q,h,k)
            E=block(plus(a,q,1-t),O,O,plus(c,q,t))
        v=coeff(D,h,k)
        for B in numbers('-2 0 1.3 9'):
            rho=physical(D,h,k,B)
            need(rho==response(v,B),'direct coupled equations')
            if n>=100:
                other=physical(E,h,k,B)
                need(other==plus(rho,q,t*(1-t)),'relative drag shift')
                if B:
                    x,y=(rho[0][0],rho[1][1])
                    cross=(rho[0][1]+rho[1][0])/2
                    Y=(rho[1][0]-rho[0][1])/2
                    top=Y**2*((1+1/(v[3]*B*B))/(4*t*(1-t))-1)
                    need(0<x*y-cross*cross<=top,'extended determinant ceiling')
                    both+=1
    need(both==300,'drag sample size')
    print('PASS. 800 exact direct solves, 400 drag translations and 300 determinant checks.')

def incremental():
    records=[]
    for T,case,spec,total in [
        (3,'expanded','1.1 1.2 .02 0 0',Q(987)),
        (3,'calibration','1.1 1.2 .02 .02 .05',Q(987)),
        (3,'waveforms','1.1 1.2 .02 0 0',Q(1004)),
        (3,'transfer_5pct','1.1 1.2 .02 0 0',Q('1036.35')),
        (2,'journal_relaxed','3 3 0 0 0',Q('4.71')/DENS),
        (17,'journal_relaxed','2 2 0 0 0',Q('4.71')/DENS)]:
        B,X,Y=bar(T)
        ex,ey,db,dg,ds=numbers(spec)
        m=B.index(Q('4.2'))
        need((1-ds)*min(X[m]-X[0],X[-1]-X[m])>2*ex,'longitudinal order')
        t=(X[m]-X[0]+2*ex/(1-ds))/(X[-1]-X[0])
        z=z_limit(B[0]+db,B[m]-db,B[-1]+db,t)
        ell,c=B[0]-db,B[-1]-db
        # The Hall slope falls for all admissible choices.
        need(((1-dg)*Y[m]-ey)/(B[m]+db)>((1-dg)*Y[-1]+ey)/c,
             'Hall ordering at low gain')
        need(Y[m]/(B[m]+db)>Y[-1]/c,'Hall ordering derivative')
        b=CONV/total
        y=(1+dg)*Y[-1]+ey
        need(y>b*c and y*(1+ell**2/c**2)<2*b*c and z*ell**2<1,'monotone endpoints')
        det_upper=(y/c-b)**2*z*((c*c-ell**2)/(1+z*ell**2))**2
        low=(1-ds)*(X[-1]-X[0])-2*ex
        need(low>0 and low**2>det_upper,'nonzero signal')
        gap=low-det_upper/low
        records.append([T,case,round_bound(total,9,True),*spec.split(),round_bound(z,12,True),
            round_bound(low,7),sqrt_upper(det_upper,8),round_bound(gap,8),round_bound(3*gap/4,8)])
    save('increment_bound','T_K case cap_T ex ey db dg ds z_upper D_min P_max full_lower three_lower',records)
    print('PASS. Three-axis increments',[(r[1],r[-1]) for r in records])

def cancelling():
    # A single counterexample at 3 K. Use the archived physical
    # tensors rounded as shown in the witness table, exact counts,
    # and the published common coordinate displacements in density.py.
    B,X,Y=bar(3)
    r,=[r for r in rows('checked/bar_split_witnesses') if r['case']=='upper_pair_expanded']
    A=mat(Q(r['A1x']),0,0,Q(r['A1y']))
    C=mat(Q(r['A2x']),0,0,Q(r['A2y']))
    h,k=CONV/168,CONV/819
    D=block(A,O,O,C)
    shifts=numbers('.02 0 .0008147 .0165496 .02 0 0 -.02')
    need(len(shifts)==len(B) and max(map(abs,shifts))<=Q('.02'),'shared coordinates')
    ref=physical(D,h,k,B[-1]+shifts[-1])
    delta=ref[0][0]-ref[1][1]
    need(delta>0,'shift size')
    G=mat(0,0,0,delta)
    D1=plus(D,product(S,G,trans(S)))
    v=coeff(D1,h,k)
    test=[];previous=None
    for i,(b,s,x,y) in enumerate(zip(B,shifts,X,Y)):
        field=b+s
        rho=physical(D,h,k,field)
        out=physical(D1,h,k,field)
        need(out==response(v,field)==plus(rho,G),'shifted coupled tensor')
        need(abs(out[0][0]-x)<Q('1.034') and abs(out[1][0]-y)<Q('1.134'),'counterexample fits')
        need(out[0][1]+out[1][0]==0,'axes')
        if not i:previous=out
        dx,dy=out[0][0]-previous[0][0],out[1][1]-previous[1][1]
        span=abs(dx-dy)*3/4
        test.append([str(float(b)),str(float(field))]+[round_bound(v,9) for v in
            [out[0][0],rho[1][1],out[1][1],out[1][0],delta,dx,dy,span]])
    need(out[0][0]==out[1][1] and span>Q('13.17'),'cancellation / two-field survival')
    save('cancellation','grid_T field_T xx bare_yy shifted_yy Hall added_yy delta_x delta_y three_increment',test)
    print('PASS. Same bar readings, last-field range exactly zero, incremental range',test[-1][-1])

if __name__=='__main__':
    random_audit()
    incremental()
    cancelling()
