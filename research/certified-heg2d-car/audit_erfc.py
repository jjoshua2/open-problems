"""Independent erfc numerical falsification and exact rational series controls."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from fractions import Fraction as Q
import math,numpy as np
from run import erfc,cast,V,PI,rsqrt
# Direct rational Taylor series at fixed x, no reuse of array interval polynomial.
def exact_erfc(x):
    t=Q(1);s=Q(1);z=x*x
    for j in range(1,301):
        t*=-z/j;s+=t/(2*j+1)
    t*=-z/301;rem=t/603
    slo=min(s,s+rem);shi=max(s,s+rem)
    rt=rsqrt(PI)
    return 1-2*x*shi/rt.l,1-2*x*slo/rt.h
xs=sorted(set([Q(i,20) for i in range(121)]+[Q('3.099999'),Q('3.1'),Q('3.100001'),Q('0.000001')]))
for x in xs:
    z=cast(x); e=erfc(V([z.l],[z.h])); lo,hi=exact_erfc(x)
    assert Q.from_float(float(e.l[0]))<=lo<=hi<=Q.from_float(float(e.h[0])),(x,e.l,e.h,float(lo),float(hi))
print(len(xs),'independent exact rational erfc comparisons passed',flush=True)
# Additional independent high-precision falsification of large-argument tail enclosure.
import mpmath as mp
mp.mp.dps=100
for i in range(61,201):
    x=Q(i,10);z=cast(x);e=erfc(V([z.l],[z.h])); ref=mp.erfc(mp.mpf(x.numerator)/x.denominator)
    assert mp.mpf(float(e.l[0]))<=ref<=mp.mpf(float(e.h[0])),(x,e.l,e.h,ref)
print('140 high-precision large-argument erfc checks passed',flush=True)
