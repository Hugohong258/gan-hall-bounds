"""Sharp lower limits for arbitrary positive scalar spectra with coupling.
No numerical minimizer, root library or mobility grid. Trial values in
positive.json are treated as untrusted rational numbers.
"""
import json
from density import CONV,DENS,ROOT,Q,need,save,dec
from bar_direction import round_bound
from record_check import bar,STRESS
from oracle import add,times,bernstein,halves

def positive(B,r):
    # Multiply r.K(t) by all distinct positive denominators. The variable
    # t is a relaxation parameter in 1/T, not a channel mobility.
    J={j%8 for j in range(16) if r[j]}
    def mult(p,i):
        for j in sorted(J):
            if i!=j:p=times(p,[1,0,B[j]**2])
        return p
    poly=[Q(0)]
    for i in sorted(J):
        poly=add(poly,mult([r[8+i]*B[i],r[i]*B[i]**2],i))
    stack=[(bernstein(poly),0)]
    leaves=depth=0
    while stack:
        a,n=stack.pop()
        if min(a)>0:
            leaves+=1
            depth=max(depth,n)
        else:
            need(n<80,'no certificate of global nonnegativity')
            stack.extend((z,n+1) for z in halves(a))
    return leaves,depth

def dual(B,item):
    y=[Q(0)]*16
    need(len(item['indices'])==len(item['dual']),'dual dimension')
    for j,val in zip(item['indices'],item['dual']):
        need(0<=j<16,'index')
        y[j]=Q(val)
    y[7]-=sum(y[:8])  # cancel R exactly
    y[15]+=Q('1e-22') # lift any rounded double zeros
    h=sum(y[j+8]*t for j,t in enumerate(B))
    need(h>0 and sum(y[:8])==0,'normalization')
    y=[v/h for v in y]
    return y,*positive(B,y)

def primal(data,item):
    R=Q(item['R']);a=Q(item['optimum']);cap=Q(item['cap_T'])
    b=CONV/cap if cap else a
    t,w=list(map(Q,item['tau'])),list(map(Q,item['weights']))
    need(len(t)==len(w)==len(set(t)) and min([R,b,*t,*w])>0,'passive data')
    Xpred=[];Ypred=[]
    for B in data[0]:
        Xpred.append(R+sum(c*v*B**2/(1+(v*B)**2) for c,v in zip(w,t)))
        Ypred.append(b*B+sum(c*B/(1+(v*B)**2) for c,v in zip(w,t)))
    err=[x-y for x,y in zip(Xpred+Ypred,data[1]+data[2])]
    return b,max(map(abs,err)),[R,t,w],Xpred,Ypred

def channels(Bs,b,pars,X,Y):
    # Z(s) strictly increases between poles on the real s-axis.
    # Enclose all m+1 roots at s=-lambda and invert their residues.
    R,t,w=pars
    def z(x):
        return R-b*x-sum(c*x/(1-r*x) for r,c in zip(t,w))
    def dz(x):
        return b+sum(c/(1-r*x)**2 for r,c in zip(t,w))
    ends=[Q(0)]+sorted(1/r for r in t)
    right=ends[-1]*2
    while z(right)>=0:right*=2
    ends.append(right)
    sol=[]
    for l,h in zip(ends,ends[1:]):
        for i in range(130):
            m=(l+h)/2
            if z(m)>0:l=m
            else:h=m
        need(z(l)>=0>=z(h),'root enclosure')
        lam=(l+h)/2
        sol.append([lam,dz(lam)])
    need(abs(sum(1/k for _,k in sol)-1/b)<Q('1e-25'),'residue sum')
    for B,u,v in zip(Bs,X,Y):
        # Directly sum the reconstructed independent conductivities.
        a=sum(x/(j*(x*x+B*B)) for x,j in sol)
        q=sum(B/(j*(x*x+B*B)) for x,j in sol)
        need(max(abs(a/(a*a+q*q)-u),abs(q/(a*a+q*q)-v))<Q('1e-22'),'spectral inversion')
    return sol

def stress(data,r,params):
    # For a constant passive response |X'|<=Y/B-b, |Y'|<=Y/B.
    # At intermediate fields Y/B <= (gY_obs+ey)/(B-db). Retain b
    # on the left. Gain and longitudinal scale are common to all pairs.
    B,X,Y=data
    db,ex,ey,dg,ds=params
    px=sum(u*x for u,x in zip(r[:8],X))
    py=sum(u*y for u,y in zip(r[8:],Y))
    sx=sum(map(abs,r[:8]))
    sy=sum(map(abs,r[8:]))
    const=px+ds*abs(px)+ex*sx+ey*sy
    def rhs(g):
        return const+g*py+db*sum((abs(r[i])+abs(r[8+i]))*(g*Y[i]+ey)/(B[i]-db)
                                  for i in range(8))
    return max(rhs(1+dg),rhs(1-dg))/(1+db*sx)

def main():
    inp=json.loads((ROOT/'positive.json').read_text(encoding='utf8'))
    need(len(inp)==8 and {(t['T'],t['cap_T']) for t in inp}==
         {(T,S) for T in [2,3,17,20] for S in (0,987)},'all cases')
    limits=[];weights=[];witness=[];grid=[];curves=[]
    for item in inp:
        T,cap=item['T'],item['cap_T']
        data=bar(T)
        B,X,Y=data
        r,n,dep=dual(B,item)
        b,peak,pars,x,y=primal(data,item)
        need(sum(v*p for v,p in zip(r[8:],B))==1,'Hall coefficient')
        center=sum(u*v for u,v in zip(r,X+Y))
        L=sum(map(abs,r))
        if cap:
            need(b==CONV/cap,'prescribed total')
            low=(b-center)/L
            high=peak
        else:
            need(peak<=1 and center+L>0,'physical feasibility')
            low=CONV/(center+L)
            high=CONV/b
        need(0<low<=high<low+Q('1e-8'),'gap')
        print(T,cap,'[',round_bound(low),round_bound(high,8,True),']',n,'cells')
        limits.append([T,cap,'ohm' if cap else 'T',round_bound(low),round_bound(high,8,True),n,dep,
                       len(pars[1])+1,dec(b,12),dec(CONV/b,10),dec(CONV/b*DENS,10),dec(peak,12),
                       dec(center,12),dec(L,12)])
        roots=channels(B,b,pars,x,y)
        for j,(lam,h) in enumerate(roots,1):
            witness.append([T,cap,j,dec(10000/lam,10),dec(CONV/h,10),dec(CONV/h*DENS,11),dec(h,11)])
        for j,p in enumerate(B):
            weights.append([T,cap,dec(p,2),dec(r[j],15),dec(r[8+j],15)])
            curves.append([T,cap,dec(p,2),dec(x[j],12),dec(y[j],12),dec(x[j]-X[j],12),dec(y[j]-Y[j],12)])
        for tag,cfg in STRESS:
            upper=stress(data,r,list(map(Q,cfg.split())))
            need(upper>0,'positive dual upper bound')
            grid.append([T,cap,tag,round_bound(CONV/upper),round_bound(CONV/upper*DENS)])
    save('positive','T_K cap_T unit lower upper leaves depth carriers b realized_T n_1e13 peak_ohm '
         'dual_center dual_L1',limits)
    save('positive_weights','T_K cap_T B_T gamma_X gamma_Y',weights)
    save('positive_witness','T_K cap_T index mu_cm2Vs freq_T n_1e13 h',witness)
    save('positive_stress','T_K dual_for_cap case lower_T n_min_1e13',grid)
    save('positive_curves','T_K cap_T B_T X_hat Y_hat err_X err_Y',curves)
    print('PASS. Unbounded positive relaxation range and explicit carriers.')

if __name__=='__main__':main()
