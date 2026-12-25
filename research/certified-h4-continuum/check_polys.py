from fractions import Fraction as F
import random,math
from poly_tight import polys, bern_range
from ival import I
rng=random.Random(20261225)
for kind in ['shell','ball']:
 for n in [2,4,6]:
  for test in range(50):
   cs=(F(1),)+tuple(F(rng.randrange(0,401),100) for _ in range(n))
   W,D=polys(cs,kind)
   lo=F(rng.randrange(0,1024),1024);hi=F(rng.randrange(int(lo*1024),1025),1024)
   en=[bern_range(c,I(float(lo),float(hi))) for c in (W,D)]
   for k in range(11):
    s=lo+(hi-lo)*F(k,10)
    P=sum(c*math.comb(n,j)*s**j*(1-s)**(n-j) for j,c in enumerate(cs))
    dp=sum(n*(cs[j+1]-cs[j])*math.comb(n-1,j)*s**j*(1-s)**(n-1-j) for j in range(n))
    Dp=sum(F(n,j)*(1-cs[j])*math.comb(n-1,j-1)*s**(j-1)*(1-s)**(n-j) for j in range(1,n+1))
    t=2*s
    h=(1-s)**2 if kind=='shell' else (2-t)**4*(t*t+8*t+10)/160
    dh=1-s if kind=='shell' else 3*(2-t)**3*(t*t+6*t+4)/80
    truth=[h*P,dh*P-h*dp/2+h*Dp]
    for c,v,b in zip((W,D),truth,en):
     exact=sum(x*math.comb(len(c)-1,j)*s**j*(1-s)**(len(c)-1-j) for j,x in enumerate(c))
     assert exact==v
     assert F.from_float(float(b.l))<=v<=F.from_float(float(b.h)),(s,v,b.l,b.h)
print('6600 exact rational value and interval containment comparisons passed')
