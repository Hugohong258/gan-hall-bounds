"""Three-field bounds for two Drude sheets, with exact rational comparisons.
Author data attribution and the unmodified file's SHA-256 are in certify.py.
The checksum, endpoint equalities and off-contact inequalities are checked here.
The bisection variables are squares of inverse magnetic fields, in SI.
"""
from certify import R,base,B,X,Y,check,save,outward
from math import isqrt
from dataclasses import dataclass
from typing import NamedTuple
class I(NamedTuple):
    lo:R
    hi:R
    def __neg__(self): return I(-self.hi,-self.lo)
    def __add__(self,t):
        t=interval(t)
        return I(self.lo+t.lo,self.hi+t.hi)
    __radd__=__add__
    def __sub__(self,t):return self+-interval(t)
    def __rsub__(self,t):return interval(t)+-self
    def __mul__(self,t):
        t=interval(t)
        vals=[x*y for x in self for y in t]
        return I(min(vals),max(vals))
    __rmul__=__mul__
    def __truediv__(self,t):
        t=interval(t)
        check(t.lo*t.hi>0,'interval division')
        return self*I(1/t.hi,1/t.lo)
    def __rtruediv__(self,t): return interval(t)/self
    def __pow__(self,n):
        check(n==2,'only squares')
        if self.lo<0<self.hi: return I(R(0),max(self.lo**2,self.hi**2))
        return self*self
    def sqrt(self):
        m=10**36
        check(self.lo>=0,'square root domain')
        return I(R(isqrt(self.lo*m*m//1),m),R(isqrt(self.hi*m*m//1)+1,m))
    def center(self):return (self.lo+self.hi)/2
def interval(t):return t if isinstance(t,I) else I(R(t),R(t))
@dataclass
class Problem:
    dx:R=R(1)
    dy:R=R(1)
    gain:R=R(1)
    mid:int=44
    last:int=54
    def __post_init__(self):
        i=self.mid;j=self.last
        a=self.a=B[i];b=self.b=B[j]
        self.G=self.gain*(Y[i]/a-Y[j]/b)
        self.J=self.dy*(1/a+1/b)
        self.D=self.G+self.J
        self.r=X[0]+self.dx
        self.A=(X[i]-self.dx)**2-self.r**2
        self.C=(X[j]+self.dx)**2-self.r**2
        self.phi=(X[i]-X[0]-2*self.dx)/(X[j]-X[0])
        self.zmax=self.z((X[i]-X[0]+2*self.dx)/(X[j]-X[0]))
        check(self.G>self.J>0 and 0<self.A<self.C and X[0]>self.dx,'signs')
        check(self.R(0)<self.A/self.C<self.phi<self.R(self.zmax)<1,'field ordering')
    def z(self,Rv):return (Rv-self.a**2/self.b**2)/((1-Rv)*self.a**2)
    def R(self,z):return (self.a**2/self.b**2)*(1+self.b**2*z)/(1+self.a**2*z)
    def S(self,z):return self.a**2*(1+self.b**2*z)/(self.b**2-self.a**2)
    def H2(self,z):return self.D**2*self.S(z)**2/z
    def gap(self,z):return self.C*self.R(z)-self.A-self.D**2*self.S(z)/z
    def F(self,b,z):return b**2/(1+b**2*z)
    def root(self):
        lo=self.z(self.A/self.C);hi=self.zmax
        check(self.gap(lo)<0<self.gap(hi),'root bracket')
        for _ in range(108):
            m=(lo+hi)/2
            if self.gap(m)<0:lo=m
            else:hi=m
        box=I(lo,hi)
        check(self.gap(lo)<=0<=self.gap(hi),'bisection')
        check(self.H2(box).lo>self.H2(self.zmax),'large-field endpoint')
        return box
    def common(self,z):
        fa=self.F(self.a,z);fb=self.F(self.b,z)
        d=self.D/(fb-fa)
        h=(self.gain*Y[self.mid]+self.dy)/self.a+d*fa
        return d,h
    def verify_witness(self,z,x2fun):
        """All non-contact residuals. Active rows equal +/- tolerance by construction."""
        d,h=self.common(z)
        margins=[]
        for j,t in enumerate(B):
            f=self.F(t,z)
            if j not in (0,self.mid,self.last):
                x=interval(x2fun(f)).sqrt()
                margins.append(min(x.lo-X[j]+self.dx,X[j]+self.dx-x.hi))
            if j not in (self.mid,self.last):
                y=interval(t*(h-d*f))
                margins.append(min(y.lo-self.gain*Y[j]+self.dy,self.gain*Y[j]+self.dy-y.hi))
        check(min(margins)>0,'unmodeled contact or tolerance violation')
        check(interval(h-d/z).lo>0,'high-field Hall coefficient')
        return min(margins)
    def vdp(self):
        z=self.root(); fa=self.F(self.a,z)
        p2=self.H2(z)
        k=(self.A-p2)/(2*self.r*p2.sqrt())
        check(k.lo>1,'no nontrivial anisotropy bound at this budget')
        gamma=(k+(k**2-1).sqrt())**2
        d,h=self.common(z)
        margin=self.verify_witness(z,lambda f:self.r**2+(self.A-p2)*(f/fa)+p2*(f/fa)**2)
        check(gamma.hi-gamma.lo<R('1e-23'),'interval too wide')
        return gamma,z,d,h,margin
    def directional(self):
        z=self.z(self.phi); fa=self.F(self.a,z)
        check(self.H2(z)>self.H2(self.zmax),'large-field endpoint')
        c=(X[self.mid]-self.dx-self.r)/fa
        d,h=self.common(z)
        K2=d**2/(z*c**2)
        margin=self.verify_witness(z,lambda f:(self.r+c*f)**2)
        return K2,z,c,d,h,margin
    def isotropic_gain(self):
        # Hall data alone are rescaled, holding the absolute tolerances fixed.
        z=self.z(self.phi)
        check(self.H2(z)>self.H2(self.zmax),'large-field endpoint')
        k=(X[self.mid]-self.dx-self.r)*interval(z).sqrt()/self.S(z)
        g=(k-self.J)/(self.G/self.gain)
        h=(g*Y[self.mid]+self.dy)/self.a+k*self.S(z)
        d=k/(self.F(self.b,z)-self.F(self.a,z))
        check(g.lo>1 and (h-d/z).lo>0,'gain signs')
        for j,t in enumerate(B):
            if j in (self.mid,self.last):continue
            err=t*(h-d*self.F(t,z))-g*Y[j]
            check(-self.dy<err.lo<=err.hi<self.dy,'gain residual')
        # same X as for the directional witness
        self.directional()
        return g
def run():
    folder=base/'checked';folder.mkdir(exist_ok=True)
    rows=[]
    for ex,ey,g in [(a,a,'1') for a in ['0.4','0.5','0.6','0.7','0.8','0.9','0.95','1','1.05']]+[
            ('1','1','0.98'),('1','1','1.02'),('1','1','0.95'),('1','1','1.04'),
            ('1','.95','1'),('1','1.25','1'),('.75','1','1')]:
        p=Problem(*map(R,[ex,ey,g]))
        a,z,d,h,margin=p.vdp()
        rows.append([ex,ey,g,outward(a.lo,False,10),outward(a.hi,True,10),z.sqrt().center(),d.center(),h.center(),p.r,float(margin)])
    save(folder,'vdp',['eps_X','eps_Y','gain_Y','Gamma_lower','Gamma_upper','q','d','h','r','inactive_min_margin'],rows)
    p=Problem()
    a,z,d,h,margin=p.vdp()
    k,t,c,d1,h1,m=p.directional()
    g=p.isotropic_gain()
    out=[]
    for name,w in [('Gamma',a),('q_vdp',z.sqrt()),('q_hallbar',interval(t).sqrt()),('K2_hallbar',interval(k)),('gain',g),('rho0',interval(p.r)),('d_vdp',d),('h_vdp',h),('b_vdp',h-d/z),('c_hallbar',interval(c)),('d_hallbar',interval(d1)),('h_hallbar',interval(h1))]:
        out.append([name,outward(w.lo,False,12),outward(w.hi,True,12)])
    save(folder,'geometric_constants',['quantity','lower','upper'],out)
    print('base bounds',out[:5], 'Number of VDP tests:',len(rows))
    check(R('1.84269595')<a.lo<a.hi<R('1.84269597'),'ratio regression')
if __name__=='__main__':run()
