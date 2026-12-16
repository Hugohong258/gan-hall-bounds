"""Nonempty relaxed boxes for the angular test on the journal panels.
The 1-ohm boxes under the orbit prior are deliberately not used here.
"""
from density import Q,OUT,CONV,DENS,need,save,numbers,dec,direct,diagonal,nominal
from record_check import published
from bar_direction import parallel,round_bound,sqrt_upper
import csv

def run():
    with (OUT/'record_thresholds.csv').open(encoding='utf8',newline='') as f:
        targets=list(csv.DictReader(f))
    checks=[]
    for T in [2,17]:
        data=published(T)
        B,X,Y=data
        for key,counts,e in [
           ('table1_upper',[x/DENS for x in numbers('.77 .81 3.6 3.9')],Q(3 if T==2 else 2)),
           ('upper',numbers('164 168 771 819'),Q('2.7' if T==2 else '1.6'))]:
            l,u,m,n=counts
            omega=l*n/(l+n)**2
            b=CONV/(u+n)
            c=B[-1]
            V=(Y[-1]+e)/c
            L=X[-1]-e
            ans=[]
            for p,y in zip(B[:-1],Y[:-1]):
                U=(y-e)/p
                if not U>V>b:continue
                den=(V-b)*c*c-(U-b)*p*p
                need(den>0,'positive pole interval')
                z=(U-V)/den
                D=(Y[-1]+e)**2*((1+1/(z*c*c))/(4*omega)-1)
                ans.append((Q(3,4)*(L-D/L),p,z,D))
            spread,p,z,D=max(ans)
            w=next(row for row in targets if int(row['T_K'])==T and row['count']==key)
            # Rebuild the example from its nominal anchors using exact counts.
            j=B.index(Q(w['m_T']));a=B.index(Q(w['p_T']))
            lo=Q(w['upper_ohm'])
            need(lo<e,'nonempty angular case')
            R,C,_,z0,_=nominal(data,lo,j=j,a=a)
            h=(Y[a]-lo)/B[a]
            pair=diagonal((R,C,h+(h-b)*z0*B[a]**2,z0,b),u,n)
            err=max(direct(data,pair))
            need(err<e,'explicit relaxed example')
            x,off,y,v=parallel((pair[0],0,pair[1]),(pair[3],0,pair[4]),pair[2],pair[5],c)
            need(x>=L and x*y-off*off<=D and Q(3,4)*abs(x-y)>=spread,'angular check')
            checks.append([T,key,dec(e,2),dec(p,2),round_bound(z,12),dec(L,4),sqrt_upper(D),
                      round_bound(spread),round_bound(err,8,True),dec(x),dec(y)])
    save('record_angles','T_K counts tolerance anchor z_lower X_lower detroot_upper '
         'range_lower peak_example xx yy',checks)
    print('PASS. Relaxed journal cases have direct witnesses.')

if __name__=='__main__':run()
