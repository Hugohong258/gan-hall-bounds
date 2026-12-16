"""Exact tests of Chang et al., arXiv:2501.16213v1. No optimizer required.

Verifies realizability with BOTH prescribed orbit frequencies as well as
a bound for all orientations and all distributions of their sum between
two hole sheets. All decision tests use rational arithmetic.
"""
from fractions import Fraction as Q
from pathlib import Path
import csv
from math import isqrt

ROOT = Path(__file__).resolve().parent
OUT = ROOT/'checked'
E = Q('1.602176634e-19')
HP = Q('6.62607015e-34')
CONV = HP/(2*E**2)  # sheet Hall slope * sum of spin-degenerate orbit frequencies
DENS = 2*E/(HP*10**17)  # 10^13 cm^-2 per tesla


def need(ok, detail):
    if not ok:
        raise ValueError(detail)


def rows(key):
    with (ROOT/(key+'.csv')).open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def save(key, labels, data):
    OUT.mkdir(exist_ok=True)
    with (OUT/(key+'.csv')).open('w',encoding='utf8',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(labels.split())
        writer.writerows(data)


def numbers(s):
    return list(map(Q,s.split()))


def dec(x,d=9):
    return f'{float(x):.{d}f}'


def read(T):
    data = [r for r in rows('chang_bar') if int(r['T_K'])==T]
    B,X,Y = tuple([Q(r[name]) for r in data] for name in ('B_T','X_ohm','Y_ohm'))
    need(B==numbers('1 1.8 3 4.2 5.4 6.6 7.8 9'), 'field protocol')
    return B,X,Y


def crosscheck():
    a = rows('plot_3K')
    B,X,Y = read(3)
    out = []
    need(len(a)==len(B)==8,'3 K count')
    for p,u,v,r in zip(B,X,Y,a):
        need(p==Q(r['B_grid_T']),'shared 3 K field')
        dx = u-Q(r['X_ohm'])
        dy = v-Q('18.62')*p-Q(r['W_ohm'])
        need(abs(dx)<Q('.05') and abs(dy)<Q('.06'),'3 K cross-panel differences')
        out.append([dec(p,2),dec(dx,4),dec(dy,4)])
    save('bar_overlap','B_T X_Chang_minus_S3_ohm Y_Chang_minus_S3_restored_ohm',out)
    for r in rows('chang_bar'):
        for col in ('Bx','By'):
            need(abs(Q(r[col+'_read_T'])-Q(r['B_T'])) < Q('.012'),'paired field centers')
            need(Q(r['repeat_'+col+'_T']) < Q('.011'),'field repeatability')
        need(Q(r['repeat_X_ohm'])<Q('.025') and Q(r['repeat_Y_ohm'])<Q('.075'),
             'ordinate repeatability')
    peaks = [Q(r['f2_T']) for r in rows('chang_fft')]
    need(len(peaks)==7 and min(peaks)>733 and max(peaks)<828 and max(peaks)>827,
         'displayed heavy peak range')
    return max(peaks)


def z_limit(l,m,c,t):
    # For 0<l<m<c the fractional longitudinal increment is increasing
    # in z, decreasing in l and c, and increasing in m.
    need(0<l<m<c and 0<t<1,'longitudinal anchor order')
    a = (m*m-l*l)/(c*c-l*l)
    need(a<t and a*c*c>t*m*m,'positive finite field cap')
    return (t-a)/(a*c*c-t*m*m)


def hall_limit(p,c,U,V,z):
    need(0<p<c and U>V>0 and z>0,'falling Hall slopes')
    return V-(U-V)*(1/z+p*p)/(c*c-p*p)


def nominal(data,ex,ey=None,g=Q(1),j=3,a=4):
    """Outer bound b <= cap and the curve saturating its five entries.

    g multiplies the measured Hall ordinate, not the absolute error.
    Only used when the saturating curve also meets all nonactive entries.
    """
    B,X,Y = data
    if ey is None:
        ey = ex
    l,m,p,c = B[0],B[j],B[a],B[-1]
    need(X[-1]-X[j]>2*ex and X[j]-X[0]>2*ex,'longitudinal increase')
    t = (X[j]-X[0]+2*ex)/(X[-1]-X[0])
    z = z_limit(l,m,c,t)
    u,v = (g*Y[a]-ey)/p,(g*Y[-1]+ey)/c
    b = hall_limit(p,c,u,v,z)
    h = u+(u-b)*z*p*p
    f0,fc = l*l/(1+z*l*l), c*c/(1+z*c*c)
    C = (X[-1]-X[0])/(fc-f0)
    R = X[0]-ex-C*f0
    need(b>0 and h>b and R>0 and C>0,'hole curve')
    return R,C,h,z,b


def errors(data,model,shifts=None,g=Q(1)):
    B,X,Y = data
    R,C,h,z,b = model
    shifts = shifts or [Q(0)]*len(B)
    need(len(B)==len(shifts),'one shift per field')
    dx,dy = [],[]
    for field,u,v,change in zip(B,X,Y,shifts):
        f = field+change
        dx.append(R+C*f*f/(1+z*f*f)-u)
        dy.append(f*(b+(h-b)/(1+z*f*f))-g*v)
    return max(map(abs,dx)),max(map(abs,dy))


def diagonal(model,f1,f2):
    """Construct the two diagonal sheets. Existence uses an exact root
    bracket. Return a separate rational witness close to the exact root.
    """
    R,C,h,z,b = model
    h1,h2 = CONV/f1,CONV/f2
    H = h1+h2
    need(h1*h2/H==b and h>b>0 and min(R,C,z)>0, 'asymptotic Hall density')
    t = h2/H
    N = C/(z*R)
    product = (h-b)/H
    # g(p)=(p-t)^2/[p(1-p)] increases from zero to infinity on (t,1).
    low,high = t,Q(1)
    for _ in range(90):
        p = (low+high)/2
        if (p-t)**2 < N*p*(1-p):
            low = p
        else:
            high = p
    need(t<low<high<1 and t+product/(low-t)<1,'interior diagonal solution')
    # Rounded rational axis, then form a matrix witness. The high field
    # Hall slope and the individual channel densities remain exact.
    p = Q(round(p*10**15),10**15)
    w = t+product/(p-t)
    sx = R/(p*(1-p))
    sy = H**2/(z*sx)
    need(0<p<1 and 0<w<1 and min(sx,sy)>0,'positive sheet tensors')
    return (sx*(1-p),sy*(1-w),h1,sx*p,sy*w,h2)


def direct(data,physical,shifts=None,g=Q(1)):
    """Combine the two 2x2 conductivity matrices, no rational-curve formula."""
    B,X,Y = data
    shifts = shifts or [Q(0)]*len(B)
    need(len(B)==len(shifts),'field shift count')
    dx,dy = [],[]
    for field,u,v,change in zip(B,X,Y,shifts):
        f = field+change
        xx = yy = xy = Q(0)
        for i in (0,3):
            ax,ay,hj = physical[i:i+3]
            det = ax*ay+(hj*f)**2
            xx += ay/det
            yy += ax/det
            xy += hj*f/det
        den = xx*yy+xy*xy
        dx.append(yy/den-u)
        dy.append(xy/den-g*v)
    return max(map(abs,dx)),max(map(abs,dy))


def witness(label,data,model,f1,f2,record,shifts=None,g=Q(1)):
    phys = diagonal(model,f1,f2)
    a = errors(data,model,shifts,g)
    b = direct(data,phys,shifts,g)
    need(max(abs(x-y) for x,y in zip(a,b))<Q('1e-10'),'direct inversion disagreement')
    record.append([label,dec(f1,6),dec(f2,6),dec(g,10)]+
                  [dec(k,13) for k in phys]+[dec(k,10) for k in b])
    return a


def threshold(label,data,f1,f2,out,record,j=3,a=4):
    """For fixed frequencies bracket the least common error on the nominal grid."""
    target = CONV/(f1+f2)
    def trial(delta):
        return nominal(data,delta,j=j,a=a)
    scale = 10**7
    lo,hi = scale//2,scale*3
    need(trial(Q(lo,scale))[-1]<target<trial(Q(hi,scale))[-1],'bracket not initialized')
    while hi-lo>1:
        m = (lo+hi)//2
        if trial(Q(m,scale))[-1]<target:
            lo = m
        else:
            hi = m
    L,U = Q(lo,scale),Q(hi+1,scale)
    # Exclusivity below L follows using only the three X and two Y values.
    need(trial(L)[-1]<target, 'lower bound')
    # Construct a curve at the EXACT target b. Recenter h midway between
    # the endpoint inequalities, avoiding reliance on rounded active fields.
    B,X,Y = data
    R,C,h,z,_ = trial(Q(hi,scale))
    p,c = B[a],B[-1]
    ua,vc = (Y[a]-U)/p,(Y[-1]+U)/c
    h = (ua+(ua-target)*z*p*p+vc+(vc-target)*z*c*c)/2
    model = R,C,h,z,target
    err = witness(label,data,model,f1,f2,record)
    need(max(err)<U and max(direct(data,diagonal(model,f1,f2)))<U, 'matching construction')
    out.append([label,dec(f1,2),dec(f2,2),dec(f1+f2,2),
                dec(DENS*(f1+f2),7),dec(target),dec(L,7),dec(U,7)])
    return L,U


def exclude_window(data,db,ex,ey,total):
    """Rule out b >= CONV/total throughout the independent coordinate boxes.

    The same uncertain field must explain both X and Y at a reported point.
    The x-anchor l can be maximized, and the Hall field p maximized.
    A box encloses the other two fields m,c shared between X and Y.
    """
    B,X,Y = data
    target = CONV/total
    need(db>0 and min(ex,ey)>0 and X[-1]-X[3]>2*ex,'positive scales')
    l = B[0]+db
    p = B[4]+db
    t = (X[3]-X[0]+2*ex)/(X[-1]-X[0])
    # h=(y/B)+(y/B-b)z B^2.  At each endpoint y used below this
    # decreases in B for b>=target since y < 2*b*B.
    for i in (3,4,7):
        need(Y[i]-ey>0 and Y[i]+ey<2*target*(B[i]-db),'Hall endpoint monotonicity')
    todo = [(B[3]-db,B[3]+db,B[-1]-db,B[-1]+db,0)]
    leaves,depth = 0,0
    while todo:
        ml,mh,cl,ch,k = todo.pop()
        z = z_limit(l,ml,ch,t)
        v = (Y[-1]+ey)/cl
        # Two possible Hall lower anchors. A single contradiction suffices.
        b1 = hall_limit(mh,cl,(Y[3]-ey)/mh,v,z)
        b2 = hall_limit(p,cl,(Y[4]-ey)/p,v,z)
        if min(b1,b2)<target:
            leaves += 1
            depth = max(depth,k)
            continue
        need(k<38,'failed to exclude requested frequency sum')
        if mh-ml>=ch-cl:
            mid = (ml+mh)/2
            todo.extend([(ml,mid,cl,ch,k+1),(mid,mh,cl,ch,k+1)])
        else:
            mid = (cl+ch)/2
            todo.extend([(ml,mh,cl,mid,k+1),(ml,mh,mid,ch,k+1)])
    return leaves,depth


# Existence rows give R, Cx, h, q^2, then eight field changes in tesla.
# One shared field is used per pair. All constants are exact decimals.
WINDOWS = (
    ('.6 .7 .02 1015 1015.41',
     '190.610240 1.3152979 18.3088726 .0249181 .02 0 .0081411 .0157088 .02 0 0 -.02'),
    ('1.1 1.1 .01 990.37 990.38',
     '189.946395 1.5137142 18.4469444 .0303766 .01 0 0 -.0000666 .01 0 0 -.01'),
    ('1.1 1.2 .01 987.00 987.01',
     '189.949462 1.5104768 18.3652664 .0302889 .01 0 0 .0030186 .01 0 0 -.01'),
    ('1.1 1.2 .02 983.19 983.20',
     '189.931541 1.4991091 18.2444027 .0299188 .02 0 .0000612 .0169216 .02 0 0 -.02'),
    ('1.2 1.4 .03 971.23 971.24',
     '189.774468 1.5276298 18.0571745 .0306269 .03 0 .0141164 .03 .0278948 0 0 -.03'),
)


def shifted(data,record):
    out = []
    for index,(span,params) in enumerate(WINDOWS):
        ex,ey,db,low,high = numbers(span)
        count,depth = exclude_window(data,db,ex,ey,low)
        R,C,h,z,*shifts = numbers(params)
        need(max(map(abs,shifts))<=db,'field shift outside tolerance')
        model = R,C,h,z,CONV/high
        errs = witness('window_'+str(index),data,model,Q(168),high-168,record,shifts)
        need(errs[0]<ex and errs[1]<ey,'window witness')
        out.append([dec(ex,2),dec(ey,2),dec(db,3),dec(low,2),dec(high,2),count,depth,
                    dec(errs[0]),dec(errs[1])])
    # Explicit joint compatibility at the upper ends of both quoted ranges.
    R,C,h,z,*shifts = numbers('190.022646 1.473915 18.2560762 .0292362 '
                              '.02 0 .0008147 .0165496 .02 0 0 -.02')
    need(max(map(abs,shifts))<=Q('.02'),'shared field offset')
    model = R,C,h,z,CONV/987
    dx,dy = witness('upper_pair_expanded',data,model,Q(168),Q(819),record,shifts)
    need(dx<Q('1.034') and dy<Q('1.134'),'expanded upper-frequency pair')
    save('bar_windows','EX_ohm EY_ohm EB_T sum_lower_T sum_upper_T leaves depth '
         'witness_peak_X_ohm witness_peak_Y_ohm',out)


def gain(data,cases,record):
    # At 1 ohm b_cap is affine increasing in g. A matching exact
    # construction at g_* proves the least upward multiplier, g>=1.
    curve = lambda g: nominal(data,Q(1),g=g)
    b = curve(Q(1))[-1]
    slope = 10*(curve(Q('1.1'))[-1]-b)
    need(slope>0,'upward slope')
    out = []
    for name,f1,f2 in cases:
        target = CONV/(f1+f2)
        g = 1+(target-b)/slope
        need(g>=1 and curve(g)[-1]==target,'gain equality')
        err = witness('gain_'+name,data,curve(g),f1,f2,record,g=g)
        need(max(err)==1,'gain matches every observation')
        # A second nuisance is addition of a constant slope to Y/B.
        off=target-b
        R,C,h,z,_=curve(Q(1))
        shifted_data=(data[0],data[1],[v+off*p for v,p in zip(data[2],data[0])])
        shifted_model=(R,C,h+off,z,target)
        err=witness('slope_'+name,shifted_data,shifted_model,f1,f2,record)
        need(off>=0 and max(err)==1,'offset sufficiency')
        factor=target/b
        err=witness('count_'+name,data,curve(Q(1)),f1*factor,f2*factor,record)
        need(max(err)==1,'common density multiplier')
        out.append([name,dec(f1+f2,2),dec(g,10),dec(100*(g-1),7),dec(off,9),
                    dec(100*(target/b-1),7)])
    save('bar_gain','case sum_T G_min upward_percent slope_min_ohm_per_T count_increase_percent',out)


def deletion(data,record):
    """Every one-pair deletion on the nominal 3 K grid.
    The stated five anchors prove necessity. Saturation of the full
    remaining record proves sufficiency, independent of how they were found.
    """
    out=[]
    for omit in range(8):
        ids=[k for k in range(8) if k!=omit]
        reduced=[[v[k] for k in ids] for v in data]
        B=reduced[0]
        j=ids.index(4 if omit in (0,3) else 3)
        a=ids.index(3 if omit in (4,7) else 4)
        trial=nominal(reduced,Q(1),j=j,a=a)
        total=CONV/trial[-1]
        err=witness('omit_'+str(omit),reduced,trial,Q(168),total-168,record)
        need(max(err)==1 and total>Q('972.98') and ((total>987)==(omit!=7)),
             'deletion check')
        out.append([dec(v,2) for v in [data[0][omit],B[0],B[j],B[-1],B[a]]]+
                   [dec(total,8),dec(total*DENS,8)])
    save('bar_deletion','omitted_T X_low_T X_middle_T common_end_T Y_middle_T '
         'sum_min_T n_min_1e13_per_cm2',out)


def main():
    largest = crosscheck()
    data = read(3)
    record,out = [],[]
    cases = [('central',Q(166),Q(795)),('upper',Q(168),Q(819)),
             ('outer_illustration',Q(168),largest),('double_width',Q(170),Q(843))]
    for label,f1,f2 in cases:
        threshold('3K_'+label,data,f1,f2,out,record)
    # 20 K is a transfer sensitivity exercise only. No SdH frequency
    # at 20 K is assumed to have been measured.
    for label,f1,f2 in cases[:2]:
        threshold('20K_if_'+label,read(20),f1,f2,out,record,a=3)
    save('bar_frequency','case f1_T f2_T sum_T n_1e13_per_cm2 b_ohm_per_T '
         'min_error_lower_ohm min_error_upper_ohm',out)
    gain(data,cases[:3],record)
    shifted(data,record)
    deletion(data,record)
    floors = []
    for T,a in [(3,4),(20,3)]:
        for d in (numbers('.5 .75 1 1.25 1.5 2') if T==3 else numbers('1')):
            trial = nominal(read(T),d,a=a)
            b = trial[-1]
            total = CONV/b
            f1 = Q(166)
            err = witness('floor_'+str(T)+'_'+str(d),read(T),trial,f1,total-f1,record)
            need(max(err)==d,'feasibility of the exact nominal floor')
            floors.append([T,dec(d,2),dec(trial[3]),dec(b,10),dec(total,8),
                           dec(total*DENS,8),dec(trial[0]),dec(trial[1]),dec(trial[2])])
            if d==1 and T==3:
                need(Q('1000.96')<total<Q('1000.97'),'1 ohm check')
    save('bar_floor','T_K error_ohm z_per_T2 b_max_ohm_per_T sum_min_T '
         'n_min_1e13_per_cm2 R_ohm Cx_ohm_per_T2 h_ohm_per_T',floors)
    curve=[]
    for j in range(50,201):
        d=Q(j,100)
        model=nominal(data,d)
        total=CONV/model[-1]
        phys=diagonal(model,Q(166),total-166)
        need(max(errors(data,model))==d and max(direct(data,phys))<d+Q('1e-10'),
             'sensitivity curve verification')
        curve.append([dec(d,2),dec(total,9),dec(total*DENS,9)])
    save('bar_curve','error_ohm sum_min_T n_min_1e13_per_cm2',curve)
    save('bar_split_witnesses','case f1_T f2_T multiplier A1x A1y h1 A2x A2y h2 '
         'peak_X_ohm peak_Y_ohm',record)
    print('PASS. Paired plots, density floors, frequency windows, gains,',
          len(record),'separate two-matrix checks.')


if __name__=='__main__':
    main()
