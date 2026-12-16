"""GaAs/InGaAs control. Reinsert published Table I parameters.
Parameter provenance makes these checks internal to the measured sweep.
No fitting to the newly read numbers and no reuse of the vector dashes.
"""
from density import Q,E,read,rows,numbers,save,dec,need
from current_bound import downroot
from bar_direction import round_bound

def main():
    raw=rows('well')
    scale=1/(E*10**16)
    trace=[];scores=[];checks=[]
    for panel,params in [('a','1.66 3.31 0 0'),('c','1.88 3.22 .8 .08'),('d','2.01 2.74 2.4 .06')]:
        n,m,k,v=numbers(params)
        obs={Q(r['B_T']):(Q(r['X_ohm']),Q(r['Y_ohm'])) for r in raw if r['panel']==panel}
        for ix in ([0,1] if k else [0]):
            errors=[]
            for B,(x,y) in sorted(obs.items()):
                g=h=0
                for den,mu in [(n,m),(ix*k,v)]:
                    xx=den*mu/(1+(B*mu)**2)
                    g+=xx
                    h+=xx*B*mu
                X=scale*g/(g*g+h*h)
                Y=scale*h/(g*g+h*h)
                errors.append((X-x,Y-y))
                trace.append([panel,ix,dec(B,1),dec(x,5),dec(y,5),dec(X),dec(Y),dec(X-x),dec(Y-y)])
            rms=downroot(sum(a*a+b*b for a,b in errors)/(2*len(obs)))
            peak=[max(map(abs,t)) for t in zip(*errors)]
            if ix or panel=='a':
                need(peak[0]<5 and peak[1]<13,'table control envelope')
            scores.append([panel,ix,dec(n,2),dec(m,2),dec(k*ix,2),dec(v*ix,2),
                           dec(rms),*[round_bound(a,8,True) for a in peak]])
    for panel,n in zip('abcd',numbers('1.66 1.76 1.88 2.01')):
        obs={Q(r['B_T']):(Q(r['X_ohm']),Q(r['Y_ohm'])) for r in raw if r['panel']==panel}
        for name,ex,ey,db in [('table',Q(5),Q(13),Q('.01')),('span',Q(6),Q(20),Q('.05'))]:
            p,c=Q('.6'),Q('1.2')
            x,y=obs[p]
            z,w=obs[c]
            ast,b=(y+ey)/(p-db),(w+ey)/(c-db)
            lo=max(0,z-x-2*ex)
            cap=min(ast-2*(c+db)*lo/((c+db)**2-(p-db)**2),
                    b-2*(p-db)*lo/((c+db)**2-(p-db)**2))
            need(cap>0,'nonpositive Hall cap')
            checks.append([panel,name,dec(n,2),dec(db,2),str(ex),str(ey),
                           round_bound(scale/min(ast,b)),round_bound(scale/cap)])
    critical=[]
    from itertools import combinations
    for panel,n in zip('abcd',numbers('1.66 1.76 1.88 2.01')):
        obs=[tuple(Q(r[v]) for v in ('B_T','X_ohm','Y_ohm')) for r in raw if r['panel']==panel]
        b=scale/n
        for db,ex in [(Q('.01'),3),(Q('.02'),6),(Q('.05'),6)]:
            base=max([Q(0)]+[(p-db)*b-y for p,x,y in obs])
            both=[]
            for (p,x,y),(c,z,w) in combinations(obs,2):
                if c-db<=p+db:continue
                L=2*max(0,z-x-2*ex)/((c+db)**2-(p-db)**2)
                both.append((max(base,(p-db)*(b+(c+db)*L)-y,(c-db)*(b+(p-db)*L)-w),p,c))
            upper,p,c=max(both)
            if panel=='d':need(upper>base+9,'gain over single-field test')
            critical.append([panel,dec(n,2),dec(db,2),ex,dec(p,2),dec(c,2),
                             round_bound(base),round_bound(upper)])
    save('well_required','panel n1 dB ex p_T c_T Hall_ey joint_ey',critical)
    save('well_table','panel include_parallel n1 mu1 nparallel muparallel rms max_X max_Y',scores)
    save('well_rows','panel include_parallel B_T X Y pred_X pred_Y err_X err_Y',trace)
    save('well_stress','panel case n1 dB ex ey Hall_min two_field_min',checks)
    print('PASS. Recomputed well reference curves from Table I.')

if __name__=='__main__':main()
