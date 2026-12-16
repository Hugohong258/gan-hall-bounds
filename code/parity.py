"""Observed parity components of the journal symbols, with no cause inferred."""
from density import rows,Q,dec,save,need,CONV,numbers
from record_check import published,tensor_bound,STRESS
from current_bound import bound,downroot
from bar_direction import round_bound

def data(T,j):
    B,X,Y=published(T,j)
    obs=[r for r in rows('published_points') if int(r['T_K'])==T and int(r['variant'])==j]
    plus=[];minus=[]
    for p in B:
        low,high=[next(r for r in obs if Q(r['B_T'])==s*p) for s in (-1,1)]
        plus.append(Q(high['Y_ohm']))
        minus.append(-Q(low['Y_ohm']))
    E=[(x-y)/2 for x,y in zip(plus,minus)]
    return B,X,Y,E,plus,minus

def fit(X,Y):
    x0=sum(X)/len(X);y0=sum(Y)/len(Y)
    b=sum((x-x0)*(y-y0) for x,y in zip(X,Y))/sum((x-x0)**2 for x in X)
    return y0-b*x0,b

def score(r):
    return dec(downroot(sum(x*x for x in r)/len(r))),round_bound(max(map(abs,r)),8,True)

def run():
    out=[];view=[];test=[]
    for j in range(5):
        for T in (2,17):
            B,X,Y,E,p,m=data(T,j)
            a,b=fit(X,E)
            _,k=fit(*data(19-T,j)[1:4:2])
            # Hold out the other temperature except for its offset at 1 T.
            r=[y-a-b*x for x,y in zip(X,E)]
            tr=[y-E[0]-k*(x-X[0]) for x,y in zip(X,E)]
            out.append([T,j,dec(a),dec(b),*score(r),dec(k),*score(tr[1:])])
            for i,v in enumerate(B):
                view.append([T,j,dec(v,2),dec(X[i],4),dec(Y[i],4),dec(E[i],7),dec(p[i],6),
                            dec(m[i],6),dec(r[i]),dec(tr[i])])
            if j:continue
            for name,col in [('odd',Y),('positive',p),('negative_reflected',m)]:
                for case,cfg in STRESS[:5]:
                    args=numbers(cfg)
                    trial=(B,X,col)
                    low=tensor_bound(trial,*args)[0]
                    iso=CONV/bound(trial,Q(3),Q(9),Q(7),*args,CONV/987)[2]
                    test.append([T,name,case,round_bound(low),round_bound(iso)])
    save('parity','T_K variant intercept slope rms peak other_slope transfer_rms transfer_peak',out)
    save('parity_rows','T_K variant B_T X Y E even_plus_odd odd_minus_even resid transfer_error',view)
    save('parity_test','T_K choice case tensor_T isotropic_two_field_T',test)
    print('Parity decomposition and cross-temperature slope diagnostic complete.')

if __name__=='__main__':run()
