import json,sys
from fractions import Fraction as F
from itertools import product
from math import isqrt
from functools import lru_cache
def atan(x,n=90):
 s=sum((-1)**k*x**(2*k+1)/F(2*k+1)for k in range(n));r=s+(-1)**n*x**(2*n+1)/F(2*n+1)
 return min(s,r),max(s,r)
a,b=atan(F(1,5));c,d=atan(F(1,239));pl=16*a-4*d;pu=16*b-4*c
T0=10**40
pl=F(pl.numerator*T0//pl.denominator,T0);pu=F(-((-pu.numerator*T0)//pu.denominator),T0)
# directed rational upper cbrt and lower sqrt pi
D=10**16
def hi(x):return F(-((-x.numerator*D)//x.denominator),D)
def cuberoot(x):
 target=x.numerator*D**3//x.denominator;l=0;u=1
 while u**3<=target:u*=2
 while u-l>1:
  m=(l+u)//2
  if m**3<=target:l=m
  else:u=m
 return F(u,D)
sqrtlo=F(isqrt(pl.numerator*D*D//pl.denominator),D)
def expupper(x):
 # scaling to <=1/2, rational 36 Taylor terms and exact geometric tail then directed squaring
 assert x>=0;j=0
 while x>F(1,2):x/=2;j+=1
 z=t=F(1)
 for k in range(1,37):t=t*x/k;z+=t
 z=hi(z+t*x/37/(1-x/38))
 for _ in range(j):z=hi(z*z)
 return z
def conv(a,b):
 r={}
 for i,v in a.items():
  for j,w in b.items():r[i+j]=r.get(i+j,F(0))+v*w
 return r
@lru_cache(None)
def endpoint(lat,N,s,m,sig):
 cs={'sc':[(0,0,0)],'bcc':[(0,0,0),(1,1,1)],'fcc':[(0,0,0),(1,1,0),(1,0,1),(0,1,1)]}[lat]
 cm=len(cs);p={0:F(1)};cos={0:F(1,2),-1:F(1,4),1:F(1,4)}
 for i in range(m):p=conv(p,cos)
 b=conv(p,{0:F(1,2),-1:F(-1,4),1:F(-1,4)})
 def at(k):
  x,y,z=k;P=[p.get(v,F(0))for v in k];B=[b.get(v,F(0))for v in k]
  return P[0]*P[1]*P[2]-(B[0]*P[1]*P[2]+P[0]*B[1]*P[2]+P[0]*P[1]*B[2])/s
 a0=at((0,0,0));assert a0>0
 # ratio q^2 = (4*pi²)/(4πNm/3)^2/3; same algebra independent via 36*pi⁴.
 qu=cuberoot(F(36)*pu**4/(N*cm)**2)
 gs={};g=F(0);cnt=0
 for k in product(range(-m-1,m+2),repeat=3):
  j=sum(v*v for v in k)
  if j==0:continue
  phase=sum(1 if sum(c[i]*k[i]for i in range(3))%2==0 else -1 for c in cs)
  assert phase in [0,cm]
  if phase==0:continue
  a=at(k)
  if a==0:continue
  if j not in gs:
   q=qu*j
   gs[j]=2*q*expupper(sig*sig*q)/3
  g=max(g,(a/a0)**2*gs[j]);cnt+=1
 C=1/(2*sig*sqrtlo)+F(3,2)*sig*sig
 return N*cm*a0,g,C,cnt
for d,r in zip(json.loads(sys.argv[1]),json.loads(sys.argv[2])):
 lat,N=d['lat'],d['N'];cm={'sc':1,'bcc':2,'fcc':4}[lat];lam,s,c=map(F,[d['lam'],d['s'],d['c']])
 inj={'sc':F(1,4),'bcc':F(3,16),'fcc':F(1,8)}[lat]
 assert lam*lam<inj
 x=2*lam*pl
 # Alternating upper cos with 40 terms (highest term + at k=40).
 ch=sum((-1)**k*x**(2*k)/F(__import__('math').factorial(2*k))for k in range(41))
 assert (1-ch)/2>s
 Mlo=lam**3*4*pl*N*cm/3;Mhi=lam**3*4*pu*N*cm/3
 assert Mlo>=F(r['count_mean_lower']) and Mhi<=F(r['count_mean_upper'])
 for q in r['trials']:
  K=q['k'];m=q['m'];sig=F(q['sig']);mu,g,C,cnt=endpoint(lat,N,s,m,sig)
  assert mu==F(q['mean_smooth']) and cnt==q['active_modes']
  assert g<=F(q['gamma']) and C<=F(q['C']), (r['id'],q,float(g),float(F(q['gamma'])),float(C),float(F(q['C'])))
  # True reserve C-c may be negative for too tight bound only if inconsistent anchors, all selected positive.
  v=g*(C-c);assert v>=0 and v<=F(q['variance_rel'])
  cap=F(1)if K>=mu else v/(v+(1-F(K)/mu)**2)
  assert cap<=F(q['cap'])
  cond=F(q['cap'])<(N-Mhi)/(N-K)
  assert cond==q['strict']
  assert F(q['deterministic_cap'])>=(N-Mlo)/(N-K)
 print(r['id'],'PASS',flush=True)
