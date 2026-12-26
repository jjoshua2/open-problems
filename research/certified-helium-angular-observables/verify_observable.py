from fractions import Fraction as F
from math import factorial,comb,isqrt
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import json,hashlib
W=json.loads(Path('old_analytic_cert.json').read_text());p=W['trials'];assert len(p)==1
Z=F(p[0]['zeta']);P={(i,2*j,k):F(c)for i,j,k,c in p[0]['coefficients']};assert len(P)==len(p[0]['coefficients'])
D={(2,0,1):F(1,4),(0,2,1):F(-1,4)}
C={(2,0,1):F(1,4),(0,2,1):F(1,4),(0,0,3):F(-1,2)}
def mul(p,q):
 o=defaultdict(F)
 for (i,j,k),a in p.items():
  for (l,m,n),b in q.items():o[i+l,j+m,k+n]+=a*b
 return {k:v for k,v in o.items()if v}
@lru_cache(None)
def radial(d):
 return F(factorial(d+2))/(2*Z)**(d+3)
def total(P):
 return sum(a*radial(i+j+k)/F(2*(j+k+2)*(j+1))for (i,j,k),a in P.items())
def scale(p,c):return {k:c*v for k,v in p.items() if c*v}
def add(*ps):
 d=defaultdict(F)
 for p in ps:
  for k,v in p.items():d[k]+=v
 return {k:v for k,v in d.items()if v}
def diff(p,k):
 d=defaultdict(F)
 for ijk,v in p.items():
  if ijk[k]:
   q=list(ijk);q[k]-=1;d[tuple(q)]+=v*ijk[k]
 return d
def ds(p):return add(diff(p,0),scale(p,-Z))
pt=diff(P,1);pu=diff(P,2)
# D times physical second radial kinetic and Coulomb terms in Hylleraas variables.
Q=add(scale(mul(D,add(ds(ds(P)),diff(pt,1),diff(pu,2))),-1),
 mul({(1,0,1):F(-1)},ds(P)),mul({(0,1,1):F(1)},pt),
 mul({(2,0,0):F(-1,2),(0,2,0):F(1,2)},pu),
 mul({(1,0,2):F(-1,2),(1,2,0):F(1,2)},ds(pu)),
 mul({(2,1,0):F(-1,2),(0,1,2):F(1,2)},diff(pu,1)),
 mul({(1,0,1):F(-2),(2,0,0):F(1,4),(0,2,0):F(-1,4)},P))
Sq=mul(P,P);Dsq=mul(D,Sq);N=total(Dsq);assert N==F(W['norm'])>0
assert total(mul(P,Q))/N==F(W['rayleigh'])
print('independent exact norm and Rayleigh numerator from rational derivative PASS')
cos=total(mul(C,Sq))/N;assert -1<cos<1
# I_{m+1/2} = A_m sqrt(2)+B_m asinh(1), base I_{-1/2}=asinh(1).
@lru_cache(None)
def I(m):
 if m==-1:return F(0),F(1)
 a,b=I(m-1);return F(2**m,2*m+2)+F(2*m+1,2*m+2)*a,F(2*m+1,2*m+2)*b
@lru_cache(None)
def threshold(j,k):
 assert j%2==0 and j>=0 and k>=0
 if k%2:
  h=(k+1)//2
  return sum(F(comb(h,i),2**h*(j+2*i+1))for i in range(h+1)),F(0)
 m=k//2;ell=j//2
 A=B=F(0)
 for i in range(ell+1):
  a,b=I(m+i);fac=F((-1)**(ell-i)*comb(ell,i));A+=fac*a;B+=fac*b
 return A/2**m,B/2**(m+1)
# direct angular integration x=t/s>=0, y=u/s in [sqrt((1+x²)/2),1];
# integrate y^k then x^j, parity factor2 and overall scaling 1/4 => 1/2.
def obtuse_coeff(poly,norm):
 A=B=F(0)
 for (i,j,k),c in poly.items():
  a,b=threshold(j,k);pref=c*radial(i+j+k)/F(2*(k+1))
  A+=pref*(F(1,j+1)-a);B-=pref*b
 return A/norm,B/norm
A,B=obtuse_coeff(Dsq,N)
assert total(C)==0 and obtuse_coeff(D,total(D))==(F(1,2),F(0))
print('independent isotropic exponential product angular cos=0 and obtuse=1/2 exact control PASS')
def sqrt_bounds(x,den):
 a=isqrt(x.numerator*den*den//x.denominator);return F(a,den),F(a+1,den)
sl,sh=sqrt_bounds(F(2),10**100)
def log_bounds(x,n=250):
 t=(x-1)/(x+1);assert 0<t<1
 a=2*sum(t**(2*i+1)/F(2*i+1)for i in range(n));return a,a+2*t**(2*n+1)/((2*n+1)*(1-t*t))
# Rational summation with 100-digit denominators would grow enormous; directed fixed decimal bound on t with 45 digits sufficient, exact Taylor 150 terms.
def ln_fast(x,n=150):
 t=(x-1)/(x+1);G=10**45;tl=F(t.numerator*G//t.denominator,G);th=tl+F(1,G)
 lo=2*sum(tl**(2*i+1)/F(2*i+1)for i in range(n));hi=2*sum(th**(2*i+1)/F(2*i+1)for i in range(n))+2*th**(2*n+1)/((2*n+1)*(1-th*th))
 return lo,hi
ll,_=ln_fast(1+sl);_,lh=ln_fast(1+sh)
xl,xh=sl*ll,sh*lh
# Condense transcendental interval to finite fixed grid outward.
G=10**40
xl=F(xl.numerator*G//xl.denominator,G);xh=F(-((-xh.numerator*G)//xh.denominator),G)
pl=A+min(B*xl,B*xh);ph=A+max(B*xl,B*xh);assert 0<pl<=ph<1
# Source and independently audited exact lower / trial energy / spectral separation.
raw=Path('He_q0_s0_none.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='2c7361465083b2f452f5d00c21baf45e96df6a99'
o=json.loads(raw);assert o['instance_id']=='Atom/He_q0_s0_none' and o['params']['Z']==2 and o['params']['basis']=='none'and o['params']['N_up']==o['params']['N_dn']==1
L=F(json.loads(Path('anchor.json').read_text())['lower']);E=F(W['rayleigh']);E1=F(-5,2);assert L<=E<E1
delta=(E-L)/(E1-L);assert 0<=delta<1
_,err=sqrt_bounds(delta,10**12);cl=cos-2*err;ch=cos+2*err;gl=pl-err;gh=ph+err
assert ch<0 and gl>F(1,2)
print('norm exact',N)
print('trial cos',float(cos),'trial obtuse',float(pl),float(ph))
print('energy overlap deficit <=',float(delta),'trace distance <=',float(err))
print('ground cos interval',float(cl),float(ch),'ground obtuse probability interval',float(gl),float(gh))
def floor(x,G):return F(x.numerator*G//x.denominator,G)
def ceil(x,G):return -floor(-x,G)
res={'trial_cos_exact':str(cos),'obtuse_coefficients_A_B':list(map(str,[A,B])),'sqrt2_asinh_interval':list(map(str,[xl,xh])),'trial_obtuse_interval':list(map(str,[floor(pl,10**12),ceil(ph,10**12)])),'trace_distance_upper':str(err),'cos_ground_interval':list(map(str,[floor(cl,10**9),ceil(ch,10**9)])),'obtuse_ground_interval':list(map(str,[floor(gl,10**9),ceil(gh,10**9)])),'E1_lower':'-5/2','E0_lower':str(L),'trial_rayleigh':str(E)}
Path('rows.json').write_text(json.dumps(res,indent=2)+'\n')
