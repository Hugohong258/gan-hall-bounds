"""Regression, independent derivative and negative tests for S11-S13."""
from decimal import Decimal as D,localcontext
from hashlib import sha256
import unittest
from certify import base,R
from geometry import interval
from window import bound,figdata,witness
from bar_optimum import FULL,CUT,evaluate

class GeometryTests(unittest.TestCase):
    def test_sources(self):
        expected={
        'plot_coefficients':'227e7c0fd32ba81f90a4b2f73f8bda586e3d028c8f9c6646eb88e457aa004550',
        'plot_shared':'2bb5476ba18325fab5aa1c96521bff15b6eee99bd3de914d4e77c9964ffee257',
        'plot_2K':'391cd81cf58736e0cfea108349081d2b18ba4ced6b59889bfae63a22b78ca516',
        'plot_3K':'4c3bab23f19de475fe29f4f37779a7e48b5a0176f369f7a0d7d2f6957312c69d'}
        for tag,digest in expected.items():
            raw=(base/(tag+'.csv')).read_bytes().replace(b'\r\n',b'\n')
            self.assertEqual(sha256(raw).hexdigest(),digest)
    def test_linear_cancellation(self):
        # Fixed fields only. If measured coordinates also vary, changing the
        # reference slope changes the appropriate ordinate error intervals.
        p=figdata()
        t=bound(p,27,44,54,R(1),R(0))
        for extra in [R(27),R(-1000),R(1,3)]:
            alt={k:(b,x,y+extra*b) for k,(b,x,y) in p.items()}
            self.assertEqual(t,bound(alt,27,44,54,R(1),R(0)))
    def test_invalid_drop(self):
        p=figdata()
        p={k:(b,x,-y) for k,(b,x,y) in p.items()}
        with self.assertRaisesRegex(ArithmeticError,'Hall drop'):
            bound(p,27,44,54,R(1),R(0))
    def test_moved_bar(self):
        # A large shift of one ordinate must invalidate the printed witness.
        p=figdata(3)
        b,x,y=p[5];p[5]=(b,x+R(3),y)
        vals=['192.395','.12092','.93908','.93908','-.03470','18.62']
        with self.assertRaisesRegex(ArithmeticError,'all-field'):
            witness(p,2,vals,R('.1'),R('.002'))
    def test_binding_fields(self):
        for c in (FULL,CUT):
            r,z,coef,d,h=c.response()
            self.assertEqual(r,c.R0)
            self.assertGreater(h,d/z)
            self.assertGreater(c.margin,R('.00018'))
            self.assertLess(evaluate(*c.args(interval(z),True),c.lower)[0].hi,1)
            self.assertGreater(evaluate(*c.args(interval(z),True),c.upper)[0].lo,1)
    @staticmethod
    def raw(j,e,n,a):
        # Independent numerical computation, evaluating s,t separately and
        # using Newton iteration on the rational function instead of cubics.
        L=a.sqrt()
        def solve(k,w):
            for _ in range(22):
                k-= (k*(k*k-1-n)/(k*k-e)-j*w)/(1+(1+n-e)*(k*k+e)/(k*k-e)**2)
            if abs(k*(k*k-1-n)/(k*k-e)-j*w)>D('1e-53'):
                raise ArithmeticError('Newton convergence')
            return k
        x=solve(D('1.75'),1/L);y=solve(D('.4'),L)
        if not (0<y*y<e<1<1+n<x*x):raise ArithmeticError('wrong cubic branch')
        s=x*(e-y*y)/(e*(x*x-y*y))
        t=y*(x*x-e)/(e*(x*x-y*y))
        return s*s+t*t+(a+1/a)*s*t
    def test_derivatives(self):
        with localcontext() as ctx:
            ctx.prec=72
            dt=D('1e-21')
            for c in (FULL,CUT):
                a=D(c.lower.numerator)/D(c.lower.denominator)
                for j,e,n in [('0.61','0.55','0.26'),('.95','.76','.49'),
                              ('.65','.58','.4'),('.91','.58','.41'),('.71','.69','.32')]:
                    t=list(map(D,[j,e,n]))
                    bounds=evaluate(*map(interval,t),c.lower,True)
                    self.assertIsNotNone(bounds)
                    vals=[self.raw(*t,a)]
                    for i in range(3):
                        x=t.copy();y=t.copy()
                        x[i]+=dt;y[i]-=dt
                        vals.append((self.raw(*x,a)-self.raw(*y,a))/(2*dt))
                    for v,b in zip(vals,bounds):
                        self.assertLessEqual(b.lo,R(v))
                        self.assertGreaterEqual(b.hi,R(v))

if __name__=='__main__':unittest.main()
