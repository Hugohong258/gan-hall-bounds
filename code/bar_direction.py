"""Transport and orbit information imply an absolute directional test.
Exact rational inequalities, including a noncoaxial matrix identity audit.
Run after density.py. This program uses the Python standard library only.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt
import random,sys,csv
sys.path.insert(0,str(Path(__file__).resolve().parent))
from density import CONV, OUT, read, save, numbers, need, dec

def round_bound(x,d=8,up=False):
    den=10**d
    num=-((-x*den)//1) if up else (x*den)//1
    # Split the magnitude, since floor division of negative integers
    # would otherwise print a spurious complement in the fractional part.
    whole,frac=divmod(abs(num),den)
    return ('-' if num<0 else '')+f'{whole}.{frac:0{d}d}'

def sqrt_upper(x,d=8):
    den=10**d
    k=isqrt(int(x*den**2))+1
    need(Q(k*k,den**2)>x,'root enclosure')
    return round_bound(Q(k,den),d,True)

# f1 low/high, f2 low/high, EX,EY, field allowance, relative Hall and
# longitudinal calibration ranges (g=1 +/- dg and scale=1 +/- ds).
# The named witness is from density.py. It suffices to have ONE member
# of a box for the associated lower bound to be nonvacuous.
CASES=[
 ('expanded', '164 168 771 819 1.1 1.2 .02 0 0','upper_pair_expanded'),
 ('calibration', '164 168 771 819 1.1 1.2 .02 .02 .05','upper_pair_expanded'),
 ('nominal_relaxed', '164 168 771 819 1.25 1.25 0 0 0','3K_upper'),
 ('central_relaxed', '166 166 795 795 2 2 0 0 0','3K_central'),
 ('double_width', '162 170 747 843 1 1 0 0 0','3K_double_width'),
 ('wide', '162 170 747 843 2 2 .03 0 0','3K_double_width'),
 ('wide_calibration', '162 170 747 843 2 2 .03 .01 .03','3K_double_width'),
 # Independent transfer multipliers in [1-rho,1+rho] on the two counts.
 ('transfer_5pct', '155.8 176.4 732.45 859.95 1.1 1.2 .02 0 0','upper_pair_expanded'),
 ('transfer_10pct', '147.6 184.8 693.9 900.9 1.1 1.2 .02 0 0','upper_pair_expanded'),
 ('waveforms','162 169 700 835 1.1 1.2 .02 0 0','upper_pair_expanded'),
 ('wave_calibration','162 169 700 835 1.1 1.2 .02 .02 .05','upper_pair_expanded'),
 ('transfer_calibration','155.8 176.4 732.45 859.95 1.1 1.2 .02 .02 .05','upper_pair_expanded')
]

def bounds():
    with (OUT/'bar_split_witnesses.csv').open(encoding='utf-8',newline='') as f:
        cases={r['case']:r for r in csv.DictReader(f)}
    B,X,Y=read(3)
    rows=[];detail=[]
    for label,vals,example in CASES:
        l,u,m,n,ex,ey,db,dg,ds=numbers(vals)
        match=cases[example]
        need(l<=Q(match['f1_T'])<=u<m<=Q(match['f2_T'])<=n and
             Q(match['peak_X_ohm'])<ex and Q(match['peak_Y_ohm'])<ey and
             Q(match['multiplier'])==1 and
             (example!='upper_pair_expanded' or db>=Q('.02')),'witness in box')
        # Divide the entire Hall equation by the unknown gain. This avoids
        # treating a single common gain as independent pointwise errors.
        err=ey/(1-dg)
        cap=CONV/((u+n)*(1+dg))  # lower bound on b/g
        omega=l*n/(l+n)**2
        c=B[-1]-db
        V=(Y[-1]+err)/c
        L=(1-ds)*X[-1]-ex
        yc=(1+dg)*Y[-1]+ey
        need(0<omega<Q(1,4) and 0<L and cap<V<2*cap,'bound signs')
        options=[]
        loose=[]
        # A common positive multiplier can change the pole with field.
        # For an unrestricted common multiplier h/g stays constant.
        bmax=CONV/((l+m)*(1-dg))
        for j in range(len(B)-1):
            p=B[j]+db
            U=(Y[j]-err)/p
            if U<=V or Y[j]+err>=2*cap*(B[j]-db):
                continue
            # h/g >= U+z*p^2*(U-b/g) and <= V+z*c^2*(V-b/g).
            den=(V-cap)*c*c-(U-cap)*p*p
            need(0<p<c and den>0,'field ordering or empty test')
            zlo=(U-V)/den
            det_upper=yc**2*((1+1/(zlo*c*c))/(4*omega)-1)
            ratio_lo=L*L/det_upper
            three=Q(3,4)*max(0,L-det_upper/L)
            detail.append([label,dec(B[j],2),round_bound(zlo,12),sqrt_upper(det_upper),
                           round_bound(max(1,ratio_lo)),round_bound(three)])
            options.append((zlo,B[j],det_upper,ratio_lo,three))
            if U>bmax:
                r2=yc**2*((U-cap)/(4*omega*(U-V))-1)
                loose.append((Q(3,4)*max(0,L-r2/L),B[j],r2))
        free,anchor_free,r2_free=max(loose)
        zlo,anchor,det_upper,ratio_lo,three=max(options)
        if label=='expanded':
            need(free>Q('65.12') and anchor_free==Q('1.8'),'arbitrary scale')
            need(anchor==Q('4.2') and det_upper<Q('165.58')**2 and
                 ratio_lo>Q('1.852') and three>Q('77.77'),'nominal bar bound')
        if label=='calibration':
            need(three>Q('47.75'),'calibration stress')
        if label=='wide':
            need(three>Q('35.62'),'doubled width stress')
        # The bound applies to all admissible tensors. Check a direct example
        # as a guard against component, sign, or units mistakes.
        a,b,h,cx,cy,k=[Q(match[z]) for z in ('A1x','A1y','h1','A2x','A2y','h2')]
        end=Q(9)- (Q('.02') if example=='upper_pair_expanded' else 0)
        xx,xy,yy,Yhat=parallel((a,0,b),(cx,0,cy),h,k,end)
        need(L<=xx and xx*yy-xy*xy<=det_upper and Q(3,4)*abs(xx-yy)>=three,
             'independent computed realization')
        rows.append([label,*vals.split(),dec(anchor,2),round_bound(zlo,12),
                     dec(L,6),sqrt_upper(det_upper),round_bound(ratio_lo),round_bound(three),
                     example,dec(xx,5),dec(yy,5),
                     dec(anchor_free,2),sqrt_upper(r2_free),round_bound(free)])
    save('bar_direction','case f1lo_T f1hi_T f2lo_T f2hi_T EX_ohm EY_ohm EB_T dg ds '
         'anchor_T z_lower_per_T2 bar_lower_ohm detroot_upper_ohm ratio_lower '
         'triple_lower_ohm witness witness_xx_ohm witness_yy_ohm '
         'common_free_anchor_T common_free_detroot_upper_ohm common_free_triple_lower_ohm',rows)
    save('bar_anchors','case anchor_T z_lower_per_T2 detroot_upper_ohm ratio_lower '
         'triple_lower_ohm',detail)

def det(a):
    return a[0]*a[2]-a[1]**2

def parallel(a,b,h,k,B):
    # Invert both nonsymmetric matrices separately, add, then invert again.
    def inv(r):
        x,y,z,w=r
        d=x*w-y*z
        return [v/d for v in (w,-y,-z,x)]
    def sigma(m,H):
        x,y,z=m
        return inv((x,y-B*H,y+B*H,z))
    x,y,z,w=inv([u+v for u,v in zip(sigma(a,h),sigma(b,k))])
    return x,(y+z)/2,w,(z-y)/2

def audit():
    rnd=random.Random(1002961)
    def sample():
        x,y,v=[Q(rnd.randrange(1,60)) for _ in range(3)]
        return x*x+1,x*y,y*y+v*v+1
    for i in range(500):
        a,b=sample(),sample()
        h,k,p,c=[Q(rnd.randrange(1,150),10) for _ in range(4)]
        c+=p
        H=h+k
        s=tuple(x+y for x,y in zip(a,b))
        z=H*H/det(s)
        omega=h*k/H**2
        U=parallel(a,b,h,k,p)[-1]/p
        x,y,w,v=parallel(a,b,h,k,c)
        r2=x*w-y*y
        d=det(s)+H**2*c*c
        one,two=det(a)+h*h*c*c,det(b)+k*k*c*c
        need((r2+v*v)*d==one*two and v*d==c*(h*two+k*one),'field identities')
        need(r2<=v*v*((1+1/(z*c*c))/(4*omega)-1),'AM-GM ceiling')
        asym=h*k/H
        need((U-asym)*(1+z*p*p)==(v/c-asym)*(1+z*c*c),'Hall cancellation')
        # cond(Rs) >= x^2/det(Rs), cond(Rs) <= max(cond(A_i))
        # Compare cond+1/cond+2=tr^2/det without square roots.
        need((x+w)**2/r2<=max((u[0]+u[2])**2/det(u) for u in (a,b)),
             'condition number transfer')
    print("Directional resistance bounds passed. Verified 500 rational matrix pairs.")

if __name__=='__main__':
    bounds()
    audit()
