"""Regression and falsification tests for rational checks. Python stdlib only."""
import json, unittest
from copy import deepcopy
from certify import (R,B,base,positive_halfline,positive_interval,predict,holes_dual,
                     two_bound,rational_list)
from envelope import calc,prepare
from mobility import segment,one_sided,witness,dual_margin
cases=json.loads((base/'certificates.json').read_text(encoding='utf-8'))
mob=json.loads((base/'mobility.json').read_text(encoding='utf-8'))
class PolynomialTests(unittest.TestCase):
    def test_zero_and_padding(self):
        self.assertEqual(positive_halfline([0,0,0]),(1,0))
        self.assertEqual(positive_halfline([0,1,0]),(1,0))
    def test_narrow_negative_dip(self):
        # Both endpoints and typical grids miss the negative portion.
        h=R(1,3)
        self.assertRaises(ArithmeticError,positive_halfline,[h*h-R('1e-42'),-2*h,1])
    def test_narrow_positive_dip(self):
        h=R(3,7)
        leaves,depth=positive_halfline([h*h+R('1e-42'),-2*h,1])
        self.assertGreater(depth,50)
        self.assertGreater(leaves,50)
    def test_right_endpoint(self):
        self.assertRaises(ArithmeticError,positive_interval,[999,-1000],0,1)
        positive_interval([1,-1],0,1)
    def test_left_endpoint(self):
        self.assertRaises(ArithmeticError,positive_interval,[-1,2],0,1)
        positive_interval([-1,2],R(1,2),R(3,4))
    def test_tail(self):
        self.assertRaises(ArithmeticError,positive_halfline,[1,R('-1e-55')])
class CertificateTests(unittest.TestCase):
    def test_dim(self):
        self.assertEqual(len(B),55)
        self.assertEqual(two_bound()[0],R('1.16264172'))
    def test_hole_polarity(self):
        c=deepcopy(cases['n1'])
        c['w'][0]='-0.1'
        self.assertRaises(ArithmeticError,predict,'n1',c)
    def test_mixed_intensities(self):
        c=deepcopy(cases['mixed'])
        c['w'][0]='1e20'
        self.assertRaises(ArithmeticError,predict,'mixed',c)
    def test_non_hole_in_hole_bounds(self):
        c=deepcopy(cases['n1'])
        c['G']=['1','2']
        self.assertRaises(ArithmeticError,holes_dual,c)
    def test_inconsistent_witness(self):
        c=deepcopy(cases['n1'])
        c['r']='500'
        self.assertRaises(ArithmeticError,prepare,c)
    def test_dual_class(self):
        c=deepcopy(cases['n1'])
        c['iy'][-1]=-1
        self.assertRaises(ArithmeticError,holes_dual,c)
    def test_mass_limit(self):
        c=deepcopy(cases['n1'])
        c['cap']=4
        self.assertRaises(ArithmeticError,prepare,c)
    def test_envelope(self):
        p=[prepare(cases[k]) for k in ('n06','n075','n1','n15','n2')]
        self.assertGreater(calc(p)[0][0],0)
        self.assertRaises(ArithmeticError,calc,p+[p[0]])
    def test_mobility_sign_flip(self):
        c=deepcopy(mob['slow_exclusion'])
        c['lam'][0]='2'
        self.assertRaises(ArithmeticError,one_sided,c,'slow')
    def test_mobility_support(self):
        c=deepcopy(mob['ratio'])
        c['q'][0]='0'
        self.assertRaises(ArithmeticError,witness,c)
    def test_interval_scale(self):
        p=mob['regions'][0]
        (a,*y),(b,*z)=p['nodes'][:2]
        y,z=map(rational_list,(y,z))
        self.assertGreater(dual_margin(y,p['i']),0)
        self.assertGreater(segment(R(a)/10000,R(b)/10000,p['i'],y,z)[3],0)
        y[0]=R(2)
        self.assertRaises(ArithmeticError,segment,R(a)/10000,R(b)/10000,p['i'],y,z)
if __name__=='__main__': unittest.main()
