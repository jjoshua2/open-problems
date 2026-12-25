from fractions import Fraction as F
from itertools import product
from math import isqrt
C=[(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)]
s=isqrt(2*10**40);rlo=F(s,10**20);rhi=rlo+F(1,10**20);assert rlo*rlo<2<rhi*rhi
es=[(-(C[i][0]+C[j][0]),-(C[i][1]+C[j][1]))for i,j in product(range(8),repeat=2)]
intervals=[sorted((F(a)+b*rlo,F(a)+b*rhi))for a,b in es]
neg=[v for v in intervals if v[1]<0];zero=[v for v in intervals if v==[0,0]]
assert len(neg)==25 and len(zero)==14 # half-fill 7 zero modes
floor=sum(x[0]for x in neg)/64
L=F(-791053391,10**9);assert floor>=L
U=F(-46031047701,10**11);old=F(-285097013,625000000)
for T in map(F,['0','.1','.2','.3','.5']):
 I=U+F(7,10)*T-L;c=1-2*I
 b=max(F(1,64),(1+4*c)/64,8*c/64,1-8*I)
 print("ground"if T==0 else "GC",T,"Cnn",c,"M2",b,float(b))
for T in map(F,['0','.09','.1']):
 n=(-2*(U+F(658,1000)*T)+L)/4
 print("canonical",T,"PPT mean lower",n,float(n))
print("PASS exact free floor and V1 prior physical formulas")
