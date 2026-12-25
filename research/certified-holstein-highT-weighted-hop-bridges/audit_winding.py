from itertools import product
from fractions import Fraction as F
from math import factorial
for L in (3,4,5):
    x=F(3,4);m=0;wcounts={}
    for counts in product(product(range(3),repeat=2),repeat=L):
        f=tuple(a-b for a,b in counts)
        if len(set(f))!=1 or f[0]==0:continue
        assert all(a+b for a,b in counts)
        assert sum(a-b for a,b in counts)==L*f[0]
        m+=1;wcounts.setdefault(f[0],F(0));wcounts[f[0]]+=__import__('functools').reduce(lambda p,ab:p*x**sum(ab)/factorial(ab[0])/factorial(ab[1]),counts,F(1))
    for f,v in wcounts.items():
        b=sum(x**(a+c)/factorial(a)/factorial(c)for a,c in product(range(3),repeat=2)if a-c==f)
        assert v==b**L
    print('pure winding L',L,'multisets',m,'flows',sorted(wcounts))
print('pure periodic net circulation exact PASS')
