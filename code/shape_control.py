"""A scale-free three-point check and independent attainable curves.
The direct noncollinearity test does not profile a magnetic scale.
"""
from itertools import combinations,product
from density import Q,rows,save,need,CONV,DENS,direct,diagonal,dec
from bar_direction import round_bound
from record_check import bar
from sample_c import get_data,MAIN,profile,S,T

def limits(v):
    # A linear-fractional function with strictly signed denominator
    # has extrema on box corners.
    if v[2][0]<=v[0][1] and v[2][1]>=v[0][0]:return ['','']
    r=[(b-a)/(c-a) for a,b,c in product(*v)]
    return [round_bound(min(r),9),round_bound(max(r),9,True)]

def cross(x,y):
    # Determinant of (1, X, Y/B). It is affine separately in each entry.
    return (x[1]-x[0])*(y[2]-y[0])-(x[2]-x[0])*(y[1]-y[0])

def three(traces,idx,grid,e,d):
    def interval(j,k):
        u=Q(traces[j][k],S)
        if not j%2:return (u-e,u+e)
        p=Q(9*k,1000)
        vals=[a/b for a in (u-e,u+e) for b in (p-d,p+d)]
        return (min(vals),max(vals))
    x=[interval(idx,k) for k in grid]
    y=[interval(idx+1,k) for k in grid]
    v=[cross(a,b) for a in product(*x) for b in product(*y)]
    found=int(min(v)>0 or max(v)<0)
    return limits(x)+limits(y)+[round_bound(min(v),7),round_bound(max(v),7,True),found]

def raw_tests():
    results=[]
    for scan,minute,u,_,_ in get_data():
        for i in (0,2):
            for grid in [(10,50,110),(30,60,110)]:
                for e,d in [(15,'0'),(15,'.0045'),(15,'.009'),(20,'.009')]:
                    v=three(u,i,grid,Q(e),Q(d))
                    if scan==43 and e==15 and grid[0]==10:
                        need(v[-1] and Q(v[1])<Q(v[2]),'three-field challenge')
                    results.append([scan,minute,1+i//2,*grid,e,d,*v])
    save('sample_c_three','scan minute channel low mid high error dB xlo xhi ylo yhi detlo dethi separated',results)

def solve_line(x,y,e,positive=False):
    # Direct intersection of the scalar slope and intercept intervals.
    lo=[];hi=[]
    for i,j in combinations(range(len(x)),2):
        lo.append((y[j]-y[i]-e[j]-e[i])/(x[j]-x[i]))
        hi.append((y[j]-y[i]+e[j]+e[i])/(x[j]-x[i]))
    if positive:lo.append(0)
    need(max(lo)<=min(hi),'slope')
    q=(max(lo)+min(hi))/2
    l=max(a-b-q*t for t,a,b in zip(x,y,e))
    h=min(a+b-q*t for t,a,b in zip(x,y,e))
    need(l<=h,'intercept')
    return (l+h)/2,q

def raw_realizations():
    # Back-substitute each relaxed fit into the *untransformed* ohm data.
    p={(int(r['scan']),r['grid'],r['group']):r for r in rows('checked/sample_c_profile')}
    results=[]
    for scan,minute,u,_,_ in get_data():
        for grid,ids in [('main',MAIN),('trim',MAIN[2:]),('full',tuple(range(1,112))),('train',MAIN[::2])]:
            B=[Q(i*9,1000) for i in ids]
            groups=['pair1','pair2']+(['joint'] if grid!='train' else [])
            if grid=='main':groups+=['X1','Y1','X2','Y2']
            for tag in groups:
                row=p[scan,grid,tag]
                w=Q(row['w_low'])
                E=Q(row['E_upper'])
                x=[(b*b-1)/(1-w+w*b*b) for b in B]
                for j,key in enumerate(['X1','Y1','X2','Y2']):
                    if tag not in (key,'joint','pair'+str(1+j//2)):continue
                    r=B if j%2 else [Q(1)]*len(B)
                    values=[Q(u[j][k],S) for k in ids]
                    a,c=solve_line(x,[v/b for v,b in zip(values,r)],[E/b for b in r],not j%2)
                    peak=max(abs(v-b*(a+c*t)) for v,b,t in zip(values,r,x))
                    need(peak<=E,'direct upper bound')
                    results.append([scan,minute,grid,tag,key,dec(w,12),dec(a,11),dec(c,11),
                                    round_bound(peak,9,True),str(a),str(c)])
    save('sample_c_lines','scan minute grid group signal w intercept slope peak_upper a_exact c_exact',results)

def gan():
    records=[]
    for kelvin in [2,17,3,20]:
        B,X,Y=bar(kelvin)
        # Re-index the field by 0.2 T units, and rescale z afterwards.
        ids=tuple(int(5*b) for b in B)
        traces=[[0]*(max(ids)+1) for _ in range(2)]
        for j,k in enumerate(ids):
            need(Q(k,5)==B[j],'field calibration')
            for i,val in enumerate([X[j],Y[j]]):
                need((S*val).denominator==1,'ordinate')
                traces[i][k]=int(S*val)
        hi,w,_,_,_,_=profile(traces,[0,1],ids)
        z=w/(1-w)*Q(9,200)**2
        E=Q(hi,T)
        F=[b*b/(1+z*b*b) for b in B]
        R,C=solve_line(F,X,[E]*len(X),True)
        h,slope=solve_line(F,[y/t for y,t in zip(Y,B)],[E/t for t in B])
        b=h+slope/z
        model=(R,C,h,z,b)
        pair=diagonal(model,Q(166),CONV/b-166)
        ex,ey=direct((B,X,Y),pair)
        need(max(ex,ey)<E+Q(1,T),'direct GaN witness')
        records.append([kelvin,dec(Q(hi-1,T),7),dec(E+Q(1,T),7),dec(DENS*CONV/b,9),
                        *[dec(f,13) for f in [*model,*pair]]])
    save('shape_gan','T_K lower upper example_n_1e13 R C h z b A1x A1y h1 A2x A2y h2',records)
    print('PASS. Direct uncapped GaN realizations',[(r[0],r[1],r[2],r[3]) for r in records])

if __name__=='__main__':
    raw_tests()
    raw_realizations()
    gan()
