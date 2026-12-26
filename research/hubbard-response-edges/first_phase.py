"""Read both certified bounds without any packages. Inputs are exact strings or fractions."""
from fractions import Fraction as F
from first_uniform import bracket as lower
from sat_uniform import bracket as upper
import sys

def classify(p,u):
    u=F(u)
    if u<0:raise ValueError('repulsion only')
    a,b=lower(p);c,d=upper(p)
    if not a<b<c<d:raise ArithmeticError('bad crossing intervals')
    if u<=a:return '0'
    if u<b:return 'unresolved (0 or 2 or tie)'
    if u<c:return '2'
    if u<d:return 'unresolved (2 or 3 or tie)'
    return '3'

if __name__=='__main__':
    if len(sys.argv)==3:print(classify(*sys.argv[1:]))
    elif len(sys.argv)==1:
        for p in ('-0.35','-1/3','-0.325','-0.30'):
            a,b=lower(p);c,d=upper(p)
            assert classify(p,0)==classify(p,a)=='0'
            assert classify(p,b)==classify(p,(b+c)/2)=='2' and classify(p,d)=='3'
            for u in ((a+b)/2,(c+d)/2):
                assert classify(p,u).startswith('unresolved')
            print(p,'U=4,6,8',*(classify(p,u) for u in (4,6,8)))
    else:raise SystemExit('usage: python first_phase.py [p U]')
