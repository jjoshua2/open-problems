from fractions import Fraction as F
from math import isqrt,prod,factorial,comb
from itertools import combinations_with_replacement
from functools import lru_cache
import json
C={2:F('1106103066708001/1000000000000000'),3:F('898334428208/1000000000000')}
PI_LO=F('3.141592653589793238462643383279')
PI_HI=F('3.141592653589793238462643383280')
def ataninverse(n,N):
 x=F(1,n);p=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(N));q=p+(-1)**N*x**(2*N+1)/(2*N+1)
 return min(p,q),max(p,q)
a,b=ataninverse(2,60);c,e=ataninverse(3,60)
assert PI_LO<=4*(a+c) and 4*(b+e)<=PI_HI
L=sum(2*F(1,3)**(2*j+1)/(2*j+1)for j in range(24));H=L+2*F(1,3)**49/(49*(1-F(1,9)))
def sqrtlo(x):
 S=10**12;return F(isqrt(x.numerator*S*S//x.denominator),S)
def sqrtup(x):return sqrtlo(x)+F(1,10**12)
def ceil(x,S=10**12):return F(-((-x.numerator*S)//x.denominator),S)
def down(x):return -ceil(-x)
def sinc_lo(x):
 assert 0<=x<=3
 return max(F(0),sum((-1)**j*x**(2*j)/factorial(2*j+1)for j in range(10)))
def p3(t):
 if t==0:return F(1)
 A=lambda u:u*abs(u)
 return -(3*A(t)-2*(A(t+2)+A(t-2))+(A(t+4)+A(t-4))/2)/(8*t)
@lru_cache(None)
def p2_upper(t):
 if t==0:return F(1)
 M=128
 return min(F(1),sum(p3(sqrtlo(t*t+F(j*j,M*M)))for j in range(4*M))/(2*L*M))
def den(d,q2):
 if d==2:
  assert sqrtup(q2)<=F(19,10)
  return max(F(17753,100000),2/sqrtup(q2)-C[d])
 return 3/q2-2*C[d]
def radial(d,R,b,M=64):
 R,b=F(R),F(b);a=R*b
 if not 0<a<=3:return None
 p=sinc_lo(a);assert p>0
 inflation=(2*H if d==2 else 3*PI_HI/4)/(a**d*p**4)
 gamma=F(0)
 for j in range(4*M):
  lo=F(j,M);hi=F(j+1,M);g=den(d,b*b*hi*hi)
  if g<=0:return None
  value=p2_upper(lo)if d==2 else p3(lo)
  gamma=max(gamma,2*value*value/g)
 return dict(d=d,R=str(R),kind='radial',b=str(b),shoulder='0',inflation_upper=str(ceil(inflation)),factor=str(ceil(gamma)),grid=M)
def p(t):return sum((-1)**j*comb(4,j)*max(F(0),t+2-j)**3 for j in range(5))/4
def convolution(d,R,b,s,M=24):
 R,b,s=map(F,(R,b,s))
 t=min(F(3),s*b/sqrtup(F(d)))
 mass1=3/PI_HI *t/256*sum(sinc_lo(t*F(j,256))**4 for j in range(1,257))
 mass=mass1**d;assert 0<mass<=1
 inflation=(1+s/R)**d/mass
 grid=[(p(F(i,M)),F(i*i,M*M),F((i+1)**2,M*M))for i in range(2*M)]
 gamma=F(0);D=4/PI_LO if d==2 else F(3,2)
 for I in combinations_with_replacement(grid,d):
  qlo=sqrtlo(4*b*b*sum(x[1]for x in I));q2=4*b*b*sum(x[2]for x in I)
  g=den(d,q2)
  if g<=0:return None
  v=prod(x[0]for x in I)* (min(F(1),D/(qlo*(R+s)))if qlo>0 else 1)
  gamma=max(gamma,2*v*v/g)
 return dict(d=d,R=str(R),kind='convolution',b=str(b),shoulder=str(s),mass_lower=str(down(mass)),inflation_upper=str(ceil(inflation)),factor=str(ceil(gamma)),grid=M)
rows=[]
for d in (2,3):
 for R in [2,3,4,5,6,8,10,15,20,30,50,100]:
  b=min(F(47,100),F(9,8)/R)if d==2 else min(F(8,25),F(27,20)/R)
  row=radial(d,R,b);assert row;rows.append(row);print(row,flush=True)
for d,seq,b in [(2,[(15,'13/2'),(20,'7'),(30,'15/2'),(50,'8'),(100,'9')],'33/100'),(3,[(30,'16'),(50,'33/2'),(100,'37/2')],'17/100')]:
 for R,s in seq:
  row=convolution(d,R,b,s);assert row;rows.append(row);print(row,flush=True)
from pathlib import Path
assert rows==json.loads(Path('majorant_rows.json').read_text())
print('all32 majorants exact PASS')
