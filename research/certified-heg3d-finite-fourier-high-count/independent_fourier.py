from fractions import Fraction as F
from math import comb,factorial
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import json
J=json.loads(Path('proposals.json').read_text())
# Independent split axis-count formula: expand (6 + X+X^-1 + Y+Y^-1 + Z+Z^-1)^m
# first by number of moves per axis, then 1D binomial coefficient of (X+X^-1)^a.
@lru_cache(None)
def choose_axis(n):
 return {k:comb(n,(n+k)//2) for k in range(-n,n+1,2)}
@lru_cache(None)
def coeff(m):
 D=defaultdict(int)
 for a in range(m+1):
  for b in range(m-a+1):
   for c in range(m-a-b+1):
    v=comb(m,a)*comb(m-a,b)*comb(m-a-b,c)*6**(m-a-b-c)
    for x,vx in choose_axis(a).items():
     for y,vy in choose_axis(b).items():
      for z,vz in choose_axis(c).items():D[x,y,z]+=v*vx*vy*vz
 assert sum(D.values())==12**m
 return D
cosets={'sc':[(0,0,0)],'bcc':[(0,0,0),(1,1,1)],'fcc':[(0,0,0),(0,1,1),(1,0,1),(1,1,0)]}
@lru_cache(None)
def shells(lat,m):
 D=coeff(m);S={}
 for k,v in D.items():
  j=sum(x*x for x in k)
  if j and sum((-1)**sum(x*y for x,y in zip(k,c)) for c in cosets[lat])==len(cosets[lat]):S[j]=max(v,S.get(j,0))
 return D[0,0,0],S
# Independent directed uses Machin bound, exact root comparisons, alternate Taylor tail.
scale=10**12
def ceil(f,s=scale):return F((f.numerator*s+f.denominator-1)//f.denominator,s)
def floor(f,s=scale):return F(f.numerator*s//f.denominator,s)
def atan(t,n):return sum(F((-1)**j,(2*j+1)*t**(2*j+1)) for j in range(n))
piL=16*atan(5,30)-4*atan(239,13)
piH=16*atan(5,31)-4*atan(239,12)
pL=F('3.141592653589793238462643383279');pH=pL+F(1,10**30)
assert pL<piL<piH<pH
def cubecheck(x):
 lo,hi=0,scale
 while F(hi,scale)**3<=x:hi*=2
 while hi-lo>1:
  mid=(hi+lo)//2
  if F(mid,scale)**3<=x:lo=mid
  else:hi=mid
 return F(hi,scale)
def sqrtlo(x,s):
 lo,hi=0,s
 while F(hi,s)**2<=x:hi*=2
 while hi-lo>1:
  mid=(hi+lo)//2
  if F(mid,s)**2<=x:lo=mid
  else:hi=mid
 return F(lo,s)
@lru_cache(None)
def ehi(x):
 k=0
 while x>1:k+=1;x/=2
 # exact finite exponential through n=24; bound each subsequent factorial ratio by x/26
 term=sum(x**j/factorial(j) for j in range(25))+x**25/factorial(25)/(1-x/26)
 term=ceil(term,10**30)
 for _ in range(k):term=ceil(term**2,10**30)
 return term
@lru_cache(None)
def core(lat,N,m,sig):
 p0,B=shells(lat,m);mc=len(cosets[lat])
 u=cubecheck(36*pH**4/(N*mc)**2);C=ceil(1/(2*sig*sqrtlo(pL,10**15))+3*sig**2/2)
 vals={j:F(2*a*a,3*p0*p0)*u*j*ehi(sig**2*u*j) for j,a in B.items()}
 gg=max(vals.values())
 return p0,len(B),u,C,ceil(gg),set(j for j,v in vals.items() if v==gg)
anchors=dict(J['a']);rows=[]
for n in range(1,9):rows+=json.loads(Path(f'rows{n}.json').read_text())
for r in rows:
 lat,N=r['id'].split('/')[1].split('_')[:2];N=int(N);R=F(r['R']);M=F(r['M']);sig=F(r['sigma']);m=r['m'];mc=len(cosets[lat])
 assert R**6<(F(1,4) if lat=='sc' else F(3,16) if lat=='bcc' else F(1,8))**3*(4*pL*N*mc/3)**2
 a0,ns,u,C,g,stars=core(lat,N,m,sig)
 assert (ns,C,g)==(r['mode_shells'],F(r['C_upper']),F(r['gamma'])) and r['winning_shell'] in stars
 x=u*R**2/3;assert x<pL**2
 # exact Taylor terms grouped pairs through degree22; all remaining terms nonnegative in pairs.
 z=sum(x**(2*k)/factorial(4*k)-x**(2*k+1)/factorial(4*k+2) for k in range(6))
 ell=floor((1+z)/2,10**20);assert ell>0
 I=ceil(N*mc*F(a0,12**m)/(ell**m*R**3));assert I==F(r['I_upper'])
 v=ceil(g*(C-F(anchors[r['id']])));assert v==F(r['var_rel'])
 K=ceil(M*R**3,1);assert K==r['K'] and K<=N
 t=K/(I*R**3)-1;assert t>0
 assert ceil(v/(v+t*t))==F(r['bound']) and F(r['bound'])<F(r['baseline'])
print('Independent axis-count Fourier coefficient and exact transcendental fourth-way grouping: all743 mean/variance/cap fields PASS; cached powers',coeff.cache_info(),'core',core.cache_info())
