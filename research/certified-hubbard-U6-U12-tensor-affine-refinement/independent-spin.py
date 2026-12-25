from fractions import Fraction as F
from itertools import product
from pathlib import Path
from bisect import bisect_left,bisect_right
from functools import lru_cache
import math,json,hashlib,tarfile
T=10**18
def iv(x):
 x=F(x)*T;return math.floor(x),math.ceil(x)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):
 v=[x*y for x in a for y in b];return min(v)//T,-(-max(v)//T)
def div(a,b):
 assert b[0]>0;v=[F(x*T,y)for x in a for y in b];return math.floor(min(v)),math.ceil(max(v))
def atan(q,N):
 s=sum(F((-1)**k,(2*k+1)*q**(2*k+1))for k in range(N));z=s+F((-1)**N,(2*N+1)*q**(2*N+1));return math.floor(min(s,z)*T),math.ceil(max(s,z)*T)
PI=add(mul(iv(16),atan(5,40)),neg(mul(iv(4),atan(239,20))))
def sc(x,sin):
 term=x if sin else iv(1);out=term;xx=mul(x,x)
 for k in range(1,33):
  term=neg(div(mul(term,xx),iv((2*k)*(2*k+1)if sin else (2*k)*(2*k-1))))
  out=add(out,term)
 tail=neg(div(mul(term,xx),iv(66*67 if sin else 65*66)));e=max(abs(v)for v in tail)
 return out[0]-e,out[1]+e
M=2048
edges=[sc(mul(PI,iv(F(i,M))),False)for i in range(M+1)];sines=[sc(mul(PI,iv(F(i,M))),True)for i in range(M+1)]
# Independent endpoint-integral average cosine per cell.
means=[div(add(sines[i+1],neg(sines[i])),mul(PI,iv(F(1,M))))for i in range(M)]
yl=[-2*z[1]for z in edges[:-1]];yh=[-2*z[0]for z in edges[1:]]
assert all(a<=b for a,b in zip(yl,yl[1:]))and all(a<=b for a,b in zip(yh,yh[1:]))
pre_lo=[0];pre_av=[0]
for x,y in zip(yl,means):pre_lo.append(pre_lo[-1]+x);pre_av.append(pre_av[-1]+y[1])
@lru_cache(None)
def kin(mu):
 cnt=[0,0,0];s=F()
 for i in range(M):
  left=yl[i];right=yh[i]
  f=bisect_right(yh,mu*T-right);e=bisect_left(yl,mu*T-left);assert f<=e
  s+=F(-2*(f*means[i][1]+pre_av[f]),T)-f*mu
  s+=F((e-f)*left+pre_lo[e]-pre_lo[f],T)-(e-f)*mu
  cnt[0]+=f;cnt[1]+=e-f;cnt[2]+=M-e
 assert sum(cnt)==M*M
 return s/(M*M),cnt
for path in ('qmbl_U6_U12_tensor_transfer/spin_exclusions.json','qmbl_Hubbard_U6_stronger_affine_transfer_correction/spin_exclusions.json'):
 for r in json.load(open(path)):
  U,n,p=F(r['U']),F(r['n']),F(r['polarization_threshold']);m1,m2=F(r['mu_up']),F(r['mu_down']);assert m1>=m2
  A,c=kin(m1);B,d=kin(m2);E=A+B+m1*n*(1+p)/2+m2*n*(1-p)/2
  assert E>F(r['upper']) and F(r['strict_gap'])>0
  print(Path(path).parent.name,r['id'],'p',p,'floor',float(E),'gap',float(E-F(r['upper'])),'counts',c,d)
