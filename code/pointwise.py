"""Pointwise inversion of two uncoupled scalar Drude conductances.
Bounds apply to all positive solutions, including changes of branch.
Run independently of any curve-fitting software. Only exact rationals
are used for the assertions. Journal comparisons are exploratory.
"""
from fractions import Fraction as Q
from density import CONV,DENS,numbers,need,save,dec,direct
from current_bound import downroot
from record_check import bar
from bar_direction import round_bound

def anchors(data):
    return [(row[1],row[-1]) for row in data]

def enclose(inp,span,box):
    # h and k are the two channel Hall slopes, with h>k.
    (p,c),(xp,xc),(yp,yc)=inp
    db,ex,ey=span
    (f,F),(d,D),(g,G),(s,S)=box
    h,H=CONV/F,CONV/f
    k,K=CONV/D,CONV/d
    b,B=CONV/(F+D),CONV/(f+d)
    u,v=(g*yp-ey)/(p+db),(G*yc+ey)/(c-db)
    # U,V denote the other ends of the Hall-slope intervals.
    U,V=(G*yp+ey)/(p-db),(g*yc-ey)/(c+db)
    a=(p+db)/(s*xp-ex)
    A=(p-db)/(S*xp+ex)
    L=(c+db)/(s*xc-ex)
    need(h>U>=u>v>=V>0 and K>=k>v and 2*U<h+b,'inversion branch')
    if v<b:return None # no real scalar solution
    if u<=K:return Q(2),Q(0),Q(2) # must subdivide or exclude
    # q^2=(h+k)(y-b)[1-(h-y)(y-k)(B/X)^2].
    # On y>=b both q^2 and (y-b)(h-y) increase with y.
    # Bound the derivative of q^2/(h+k) from below over the box.
    for l,r,z in [(u,U,a),(V,v,L)]:
        need(1-z*z*((H-l)*max(0,r-k)+max(0,r-b)*(H+K-2*l))>0,
             'monotonicity of radical')
    Plo=1-(U-b)*(H-u)*a*a
    Chi=1-(v-b)*(H-v)*L*L
    need(min(Plo,Chi)>0,'positive denominator')
    qlo=downroot((h+k)*(u-B)*(1-(H-u)*(u-k)*a*a))
    qhi=downroot((H+K)*(v-b)*(1+(H-v)*(K-v)*L*L))+Q(1,10**10)
    need(qhi<h,'valid high-field heavy expression')
    # Lower anchor: y>k excludes the reversed branch, q>k exactly.
    # At the upper anchor the plus branch maximizes light mobility
    # and minimizes heavy mobility. Treat g and s as common to both.
    Z=(s*xp+ex)/(s*xc-ex)
    z=(s*xp-ex)/(s*xc+ex)
    denp=1-(u-B)*(h-u)*A*A
    light=Z*max((j+qhi)/(j+qlo) for j in (k,K))*denp/Chi
    heavy=z*(H-v)/(H-u)*min((j+qlo)/(j+qhi) for j in (h,H))
    return light,heavy,(light/heavy)*(z/Z)

def proof(T,spec):
    inp=anchors(bar(T))
    domain,config,goals=spec
    f,F,d,D=domain
    db,ex,ey,dg,ds=numbers(config)
    ml,mh,ratio=numbers(goals)
    box=((f,F),(d,D),(1-dg,1+dg),(1-ds,1+ds))
    work=[(box,0)]
    zero=valid=depth=0
    high=high_ratio=Q(0);low=Q(100)
    # Subdivide only shared parameters. Observation errors and fields
    # have already been bounded simultaneously within each cell.
    while work:
        region,deg=work.pop()
        depth=max(depth,deg)
        r=enclose(inp,(db,ex,ey),region)
        if r is None:
            zero+=1
            continue
        if r[0]<ml and r[1]>mh and r[2]<ratio:
            high=max(high,r[0]);low=min(low,r[1]);high_ratio=max(high_ratio,r[2])
            valid+=1
            continue
        need(deg<48,('desired threshold not proved',T,config,goals,[float(a) for a in r],region))
        axis=max(range(4),key=lambda i:(region[i][1]-region[i][0])/
                 region[i][0]*[Q('.4'),Q(1),Q(1),Q('.24')][i])
        x,y=region[axis]
        need(y>x,'irreducible parameter cell')
        for sub in ((x,(x+y)/2),((x+y)/2,y)):
            work.append((region[:axis]+(sub,)+region[axis+1:],deg+1))
    need(valid>0,'empty interval')
    return [round_bound(high,8,True),round_bound(low),round_bound(high_ratio,8,True),
            valid,zero,depth]

def invert(data,f1,f2):
    h,k=CONV/f1,CONV/f2
    b=h*k/(h+k)
    values=[]
    for B,X,Y in zip(*data):
        y=Y/B
        d=(h+k)*(y-b)*(1-(h-y)*(y-k)*(B/X)**2)
        q=downroot(d,10**18)
        P=1-(y-b)*(h-y)*(B/X)**2
        need(P>0 and d<h*h and y<h,'real roots')
        for branch in [1,-1]:
            if branch<0 and d>=k*k:continue
            mu=h*(k+branch*q)/(X*(h+k)*P)
            nu=k*(h-y)/(X*(h+branch*q))
            need(min(mu,nu)>0,'positive mobilities')
            a,c=h/mu,k/nu
            err=direct(([B],[X],[Y]),(a,a,h,c,c,k))
            need(max(err)<Q('1e-12'),'pointwise reconstruction')
            values.append([dec(B,2),branch,dec(10000*mu,8),dec(10000*nu,8),
                           dec(mu/nu,9),round_bound(max(err),16,True)])
    return values

PRE=numbers('164 168 771 819')
PUB=[v/DENS for v in numbers('.77 .81 3.6 3.9')]
STUDIES=[
  (3,'expanded',PRE,'.02 1.1 1.2 0 0','.805 .95 .82'),
  (3,'calibration',PRE,'.02 1.1 1.2 .02 .05','.86 .95 .88'),
  (2,'expanded',PRE,'.02 1.1 1.2 0 0','.69 1.011 .67'),
  (2,'calibration',PRE,'.02 1.1 1.2 .02 .05','.735 1.005 .715'),
  (2,'reading',PRE,'.03 1.2 1.4 0 0','.72 1.000 .70'),
  (2,'reading_cal',PRE,'.03 1.2 1.4 .02 .05','.76 .99 .75'),
  (2,'pub',PUB,'.02 1.1 1.2 0 0','.68 1.014 .65'),
  (2,'pub_cal',PUB,'.02 1.1 1.2 .02 .05','.72 1.007 .70'),
  (2,'upper_5pct',numbers('155.8 176.4 732.45 859.95'),'.02 1.1 1.2 0 0','.77 .98 .75'),
  (2,'pub_reading_cal',PUB,'.03 1.2 1.4 .02 .05','.75 .99 .73')]

def reversals():
    # Wider uncertainty: an explicit same-record pair of changes showing
    # how the inference on the heavy hole is lost. Reconstruct all fields.
    examples=[]
    for name,domain in [('pre',PRE),('article',PUB)]:
        for lab,config in [('larger','.03 1.2 1.4 1.02 .95'),('polarity','.03 1.1 3 1 1')]:
            db,dx,dy,g,s=numbers(config)
            f1,f2=domain[0],domain[-1]
            B,X,Y=bar(2)
            signs=[0,-1,0,0,0,0,0,1]
            b=[v-j*db for v,j in zip(B,signs)]
            x=[v*s+j*dx for v,j in zip(X,signs)]
            y=[v*g+j*dy for v,j in zip(Y,signs)]
            result=[r for r in invert((b,x,y),f1,f2) if r[1]==1]
            need(len(result)==8 and Q(result[1][3])-Q(result[-1][3])>Q('.1'),'heavy change sign')
            for j,row in enumerate(result):
                examples.append([name,lab,dec(f1),dec(f2),dec(B[j],2),dec(b[j],2),
                                 dec(x[j],8),dec(y[j],8),*row[2:4]])
    save('point_reversals','counts case f1 f2 B_nominal B_true X_true Y_true mu1 mu2',examples)

def run():
    reversals()
    out=[];points=[]
    for T,label,domain,config,goals in STUDIES:
        result=proof(T,(domain,config,goals))
        print(T,label,*result,flush=True)
        out.append([T,label,*[dec(v,9) for v in domain],*config.split(),*result])
    for T in (3,2,17,20):
        for name,f1,f2 in [('central',Q(166),Q(795)),('upper',Q(168),Q(819)),
                           ('pub',Q('.80')/DENS,Q('3.8')/DENS)]:
            vals=invert(bar(T),f1,f2)
            need(sum(a[1]==1 for a in vals)==8,'all positive fast-light roots')
            points.extend([[T,name,*v] for v in vals])
    save('point_bounds','T_K case f1lo f1hi f2lo f2hi dB ex ey dg ds '
         'light_upper heavy_lower ratio_upper accepted_cells excluded_cells depth',out)
    save('point_inverse','T_K counts B_T branch mu1_cm2Vs mu2_cm2Vs ratio max_check_ohm',points)
    print('PASS. Both branches checked by direct conductance addition.')

if __name__=='__main__':run()
