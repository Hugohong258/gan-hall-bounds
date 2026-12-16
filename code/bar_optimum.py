"""Sharp principal-mobility bound for the directional (Hall-bar) reading.

All inequalities here use fractions or integers, including the monotonicity
certificate and the two cubic roots. See the Supplemental Material. Only the
midpoint witness for an independent forward check is converted to floats.
"""
from certify import R,B,X,Y,check,save,base,outward
from geometry import I,interval,Problem
from dataclasses import dataclass

LOW=R('1.02927954')
HIGH=R('1.02927955')
BOX=(I(R('.61'),R('.95')),I(R('.55'),R('.76')),I(R('.26'),R('.49')))
UNIT=10**21

def floor(v):return (v*UNIT)//1
def ceil(v):return -floor(-v)
def pad(v):return I(R(floor(v.lo),UNIT),R(ceil(v.hi),UNIT))
def split(t):
    m=t.center()
    return I(t.lo,m),I(m,t.hi)

def cubic(t,e,n,fast,upper):
    """Bracket an outer positive root of x^3 - t*x^2 - (1+n)*x + t*e.
    Integer arithmetic scales every input by UNIT. On (0,sqrt(e)) and
    (sqrt(1+n),infinity) the rational function is strictly increasing.
    The small root rises with (t,e,-n), the large with (t,-e,n).
    """
    def endpoint(v,up):return ceil(v.hi) if up else floor(v.lo)
    T=endpoint(t,upper)
    E=endpoint(e,upper!=fast)
    Z=UNIT+endpoint(n,upper==fast)
    check(0<E<UNIT<Z and T>0,'cubic arguments')
    def f(m):return ((m-T)*m-UNIT*Z)*m+T*E*UNIT
    lo,hi=(UNIT,4*UNIT) if fast else (0,UNIT)
    check((f(lo)<0<f(hi)) if fast else (f(hi)<0<f(lo)),'cubic bracket')
    while hi-lo>1:
        m=(lo+hi)//2
        if (f(m)<0)==fast:lo=m
        else:hi=m
    return R(hi if upper else lo,UNIT)

def evaluate(j,e,n,a,deriv=False):
    """The test function F and, optionally, its derivatives at the extreme
    allowed normalized resistances of the fast and slow channels."""
    L=interval(a).sqrt()
    u,v=1/L,L
    def roots(b,fast):
        return I(*(cubic(j*b,e,n,fast,h) for h in [False,True]))
    x=roots(u,True);y=roots(v,False)
    sp=(1+x*y/e)/(x+y)
    sm=(1-x*y/e)/(x-y)
    cp=(a+1)**2/(4*a)
    cm=(a-1)**2/(4*a)
    F=cp*sp**2-cm*sm**2
    if not deriv:return F,x,y
    px=3*x**2-2*j*u*x-1-n
    py=3*y**2-2*j*v*y-1-n
    if not(px.lo>0>py.hi and (x**2-e).lo>0 and (e-y**2).lo>0):return None
    pp=cp*sp/(x+y)**2
    pm=cm*sm/(x-y)**2
    # Factor out the common terms before enclosing the partial derivatives.
    fj=2*(x**2-e)*(e-y**2)/e*(pp*(v/(-py)-u/px)+pm*(v/(-py)+u/px))
    m=(e-y**2)*j*u/px
    k=(x**2-e)*j*v/(-py)
    fe=2/e*(pp*(m+k-x*y*(x+y)/e)+pm*(-m+k-x*y*(x-y)/e))
    fn=2/e*((y**2-e)*(pp-pm)*x/px+(x**2-e)*(pp+pm)*y/py)
    return tuple(map(pad,[F,fj,fe,fn]))

def monotonic(target):
    # The first two derivative signs allow componentwise Hall bounds.
    stack=[(BOX,0)]
    nchecks=deep=0
    while stack:
        box,depth=stack.pop()
        val=evaluate(*box,target,True)
        if val and val[1].lo>0>val[2].hi and val[3].hi<0:
            nchecks+=1
            deep=max(deep,depth)
        else:
            check(depth<28,'monotonicity subdivision limit')
            widths=[(v.hi-v.lo)/(w.hi-w.lo) for v,w in zip(box,BOX)]
            i=widths.index(max(widths))
            for part in split(box[i]):stack.append((box[:i]+(part,)+box[i+1:],depth+1))
    return nchecks,deep

@dataclass
class Case:
    name:str
    first:int
    low:int
    mid:int
    hall:int
    lower:R
    upper:R

    def __post_init__(self):
        l,i,j,k=self.low,self.mid,self.hall,54
        self.last=k
        l2,a2,c2=B[l]**2,B[i]**2,B[k]**2
        check(0<=l2<a2<c2 and 0<B[j]<B[k],'field order')
        s=(a2-l2)/(c2-l2)
        def z(t):
            check(s<t<1 and s*c2>t*a2,'s interval')
            return (t-s)/(s*c2-t*a2)
        self.za=z((X[i]-X[l]-2)/(X[k]-X[l]))
        self.zb=z((X[i]-X[l]+2)/(X[k]-X[l]))
        self.switch=z((X[i]-X[l]-2)/(X[k]-X[l]-2))
        self.A=1/B[j]**2
        self.C=1/c2
        self.u=(Y[j]+1)/B[j]
        self.v=(Y[k]-1)/B[k]
        self.g=(self.u-self.v)/(self.A-self.C)
        self.R0=self.line(i,self.za)[0]
        self.Rmin=X[l]-1-(X[i]-X[l]+2)*l2*(1+a2*self.zb)/(a2-l2)

    def line(self,i,z):
        # The largest intercept permitted by X_low+1 and X_i-1.
        b2=B[self.low]**2
        t=B[i]**2
        h=(X[i]-X[self.low]-2)*b2/(t-b2)
        return X[self.low]+1-h*(1+t*z),-h*t

    def argument_ranges(self):
        j=self.hall;A,C,za,zb=self.A,self.C,self.za,self.zb
        check(0<self.Rmin<self.R0 and X[self.last]>X[self.mid]+2>X[self.low]+4,
              'X and baseline order')
        ul=(Y[j]-1)/B[j];vh=(Y[self.last]+1)/B[self.last]
        g,gl=self.g,(ul-vh)/(A-C)
        hmin=ul+gl*(C+za);hmax=self.u+g*(C+zb)
        def t(z):return A+C+z+A*C/z
        check(0<za<self.switch<zb and zb**2<A*C and 0<gl<g and self.v>0,'window order')
        check(self.line(self.mid,self.switch)[0]==self.line(self.last,self.switch)[0],
              'continuous upper intercept')
        J=I(hmin,hmax)/(I(self.Rmin,self.R0)*I(za,zb).sqrt())
        E=1-I(gl*t(zb),g*t(za))/I(hmin,hmax)
        N=I(((X[self.last]-1)/self.R0-1)*(1+C/zb),
            ((X[self.mid]+1)/self.Rmin-1)*(1+1/(B[self.mid]**2*za)))
        for k,w in zip((J,E,N),BOX):
            check(w.lo<k.lo<=k.hi<w.hi,'coarse input ranges')
        check(1+N.lo>E.hi*self.upper**2,'eigenvalue separation')

    def response(self):
        A,C,z,g=self.A,self.C,self.za,self.g
        H=self.u+g*(C+z)
        d=g*(A+z)*(C+z)
        coef=(X[self.mid]-1-self.R0)*(1/B[self.mid]**2+z)
        check(H>d/z>0 and coef>0,'two-hole signs')
        inactive=[]
        for k in range(self.first,55):
            f=B[k]**2/(1+z*B[k]**2)
            rx=self.R0+coef*f-X[k];ry=B[k]*(H-d*f)-Y[k]
            if k in (self.low,self.mid,self.last):
                check(rx==(-1 if k==self.mid else 1),'binding X')
            else:inactive.append(1-abs(rx))
            if k in (self.hall,self.last):
                check(ry==(1 if k==self.hall else -1),'binding Y')
            else:inactive.append(1-abs(ry))
        self.margin=min(inactive)
        check(self.margin>0,'all inactive observations')
        if self.low==0:
            _,z0,c0,d0,h0,_=Problem().directional()
            check((z,coef,d,H)==(z0,c0,d0,h0),'full-grid cross-check')
        return self.R0,z,coef,d,H

    def args(self,z,first):
        i=self.mid if first else self.last
        r,_=self.line(i,z)
        h=self.u+self.g*(self.C+z)
        j=h/(r*z.sqrt())
        T=self.A+self.C+z+self.A*self.C/z
        e=1-self.g*T/h
        n=((X[i]-1)/r-1)*(1+1/(B[i]**2*z))
        return tuple(map(pad,(j,e,n)))

    def one_dimension(self):
        stack=[(I(self.za,self.switch),True,0),(I(self.switch,self.zb),False,0)]
        nchecks=deep=0
        while stack:
            z,first,depth=stack.pop()
            j,e,n=self.args(z,first)
            val=evaluate(j,e,n,self.lower,True)
            if val:
                f,fj,fe,fn=val
                A,C,g=self.A,self.C,self.g
                h=self.u+g*(C+z)
                i=self.mid if first else self.last
                t=1/B[i]**2
                r,rp=self.line(i,z)
                jp=g/(r*z.sqrt())-j/(2*z)-j*rp/r
                ep=g*(A*C/z**2-1)/h+(1-e)*g/h
                np=-((X[i]-1)/r-1)*t/z**2-(X[i]-1)*rp*(1+t/z)/r**2
                derivative=fj*jp+fe*ep+fn*np
                if derivative.hi<0:
                    nchecks+=1
                    deep=max(deep,depth)
                    continue
            check(depth<26,'z derivative subdivision limit')
            for part in split(z):stack.append((part,first,depth+1))
        return nchecks,deep

    def verify(self):
        self.argument_ranges()
        self.response()
        nm,dm=monotonic(self.lower)
        nz,dz=self.one_dimension()
        lower,_,_=evaluate(*self.args(interval(self.za),True),self.lower)
        upper,_,_=evaluate(*self.args(interval(self.za),True),self.upper)
        check(lower.hi<1<upper.lo,'existence bracket')
        print(self.name,'Hall boxes/depth',nm,dm,'z intervals/depth',nz,dz,
              'A',float(self.lower),float(self.upper),'inactive margin',float(self.margin))
        return [str(float(self.lower)),str(float(self.upper)),outward(lower.hi,True,15),
                outward(upper.lo,False,15),nm,dm,nz,dz,self.za,self.switch,self.zb,
                self.name,self.first,self.low,self.mid,self.hall,outward(self.margin,False,12)]

FULL=Case('CSV_full',0,0,44,44,LOW,HIGH)
CUT=Case('CSV_0.50',26,30,45,44,R('1.02104277'),R('1.02104278'))
def run():
    folder=base/'checked';folder.mkdir(exist_ok=True)
    save(folder,'bar_optimum',['A_lo','A_hi','F_lo_cap','F_hi_floor','n_Hall_boxes','Hall_depth',
         'n_z_intervals','z_depth','z_first','z_switch','z_last','case','first','anchor','X_mid',
         'Y_mid','min_inactive_slack'],[t.verify() for t in [FULL,CUT]])
if __name__=='__main__':run()
