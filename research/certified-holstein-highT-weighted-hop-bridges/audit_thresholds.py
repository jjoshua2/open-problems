from fractions import Fraction as F
from math import factorial,comb
from pathlib import Path
from itertools import product
R=Path('qmbl_hop_block_count')
W={(int(d),int(b)):F(int(n),int(k))for d,b,n,k in (x.split()for x in (R/'count.log').read_text().splitlines())}
eta=F(1001,1000);N=F(99,70);assert N*N>2
for d,b,spin,T in [(1,12,2,F(47,20)),(2,12,2,F(109,20)),(3,10,2,F(42,5)),(1,12,1,F(5,3)),(2,12,1,F(77,20)),(3,10,1,F(119,20))]:
    x=eta*(N if spin==2 else 1)/T;a=W[d,b]*x**b;assert a<1
    print('block',d,spin,T,'exact 1-a >',F(int((1-a)*10**9),10**9))
def B(x,a):
    # Independent tighter 32-term upper via exp-style positive geometric tail
    lo=1 if a==0 else 0
    s=sum(x**(2*k+a)/factorial(k)/factorial(k+a)for k in range(lo,33))
    term=x**(66+a)/factorial(33)/factorial(33+a)
    return s+term/(1-x*x/F(34*(34+a)))
for spin,T,failed in [(2,F(19,10),F(9,5)),(1,F(27,20),F(5,4))]:
    x=eta*(N if spin==2 else 1)/T
    b0,b1=B(x,0),B(x,1);assert x<1 and max(b0,b1)<1
    print('bridge',spin,T,'B0',float(b0),'B1',float(b1))
    # Independent positive tail domination and circulation reference sum.
    for a in range(1,12):assert B(x,a+1)<=B(x,a)*x/(a+1)
    C=1/(1-x)**2-1
    s=sum(B(x,abs(f))for f in range(-20,21));assert s<C
    # exact lower-T failure using true sqrt2 lower rational 140/99 (not upper bound)
    q=eta*(F(140,99)if spin==2 else 1)/failed
    assert (F(140,99)**2<2)and q+q**3/2>1
for ell,h in product(range(100),range(1,9)):assert (ell+1)**(2*h)<=factorial(2*h)*comb(ell+2*h,2*h)
print('alternate exact thresholds, circulation/interval margins PASS')
