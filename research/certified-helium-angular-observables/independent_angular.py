# Independent helium observable audit: first derivative kinetic form, different angular recursion.
from fractions import Fraction as F
from math import comb,factorial,isqrt
from itertools import product
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import json,hashlib
W=json.loads(Path('old_analytic_cert.json').read_text());R=json.loads(Path('rows.json').read_text())
p=W['trials'][0];z=F(p['zeta']);P={(i,2*j,k): F(c) for i,j,k,c in p['coefficients']}
def op(*terms):
 o=defaultdict(F)
 for p,c in terms:
  for k,x in p.items():o[k]+=c*x
 return {k:x for k,x in o.items() if x}
def prod(p,q):
 o=defaultdict(F)
 for k,x in p.items():
  for l,y in q.items():o[tuple(i+j for i,j in zip(k,l))]+=x*y
 return {k:x for k,x in o.items() if x}
def d(p,i):
 o={}
 for k,x in p.items():
  if k[i]:
   l=list(k);l[i]-=1;o[tuple(l)]=x*k[i]
 return o
@lru_cache(None)
def radial(n):return F(factorial(n+2))/(2*z)**(n+3)
def integ(p):
 # First integrate v between |x| and 1, then x from 0 to 1, symmetry factor1/2.
 out=F(0)
 for (i,j,k),x in p.items():
  assert j%2==0 and min(i,j,k)>=0
  A=(F(1,j+1)-F(1,j+k+2))/F(2*(k+1))
  out+=x*radial(i+j+k)*A
 return out
D={(2,0,1):F(1,4),(0,2,1):F(-1,4)}
P2=prod(P,P);N=integ(prod(D,P2));assert N==F(W['norm'])
# Gradient form (not author second derivative). Derivatives of e^-zs times P.
A=op((d(P,0),1),(P,-z));B=d(P,1);C=d(P,2)
K=prod(D,op((prod(A,A),1),(prod(B,B),1),(prod(C,C),1)))
# 0.5[|∇1ψ|²+|∇2ψ|²] cross terms:
# D*s*(1-cosθ)/u A C = .5*s*(u²-t²) AC
# D*t*(1+cosθ)/u B C = .5*t*(s²-u²) BC
Ka=prod({(1,0,2):F(1,2),(1,2,0):F(-1,2)},prod(A,C))
Kb=prod({(2,1,0):F(1,2),(0,1,2):F(-1,2)},prod(B,C))
V=prod({(1,0,1):F(-2),(2,0,0):F(1,4),(0,2,0):F(-1,4)},P2)
E=(integ(K)+integ(Ka)+integ(Kb)+integ(V))/N
assert E==F(W['rayleigh'])==F(R['trial_rayleigh'])
cos=integ(prod({(2,0,1):F(1,4),(0,2,1):F(1,4),(0,0,3):F(-1,2)},P2))/N
assert cos==F(R['trial_cos_exact'])
# Define R_lm= integral x^(2l) ((1+x²)/2)^(m+1/2) dx = A+B X,
# X=sqrt(2)*asinh(1). Integration by parts in x, reduce l and increase m.
@lru_cache(None)
def RM(l,m):
 assert l>=0 and m>=-1
 if l==0:
  if m==-1:return F(0),F(1)
  a,b=RM(0,m-1);q=F(2*m+1,4*m+4)
  return F(1,2*m+2)+q*a,q*b
 a,b=RM(l-1,m+1);q=F(2*(2*l-1),2*m+3)
 return F(2,2*m+3)-q*a,-q*b
def Pangle(P2,N):
 aa=bb=F(0)
 for (i,j,k),x in prod(D,P2).items():
  pref=x*radial(i+j+k)/F(2*(k+1))
  if k%2:
   M=(k+1)//2;s=sum(F(comb(M,t),2**M*(j+2*t+1)) for t in range(M+1));a,b=s,F(0)
  else:a,b=RM(j//2,k//2)
  aa+=pref*(F(1,j+1)-a);bb-=pref*b
 return aa/N,bb/N
aa,bb=Pangle(P2,N)
assert (aa,bb)==tuple(map(F,R['obtuse_coefficients_A_B']))
# direct positive rational atanh identity: sqrt2 asinh 1 = sqrt2 atanh(1/sqrt2)
# = sum_{j>=0} 2^-j/(2j+1), geometric Cauchy bound.
J=220
Xlo=sum(F(1,2**k*(2*k+1)) for k in range(J));Xhi=Xlo+F(2,2**J*(2*J+1))
assert F(R['sqrt2_asinh_interval'][0])<=Xlo<=Xhi<=F(R['sqrt2_asinh_interval'][1])
plo,phi=aa+min(bb*Xlo,bb*Xhi),aa+max(bb*Xlo,bb*Xhi)
assert 0<plo<phi<1
assert F(R['trial_obtuse_interval'][0])<=plo<phi<=F(R['trial_obtuse_interval'][1])
n0=integ(D)
assert integ({(2,0,1):F(1,4),(0,2,1):F(1,4),(0,0,3):F(-1,2)})==0
assert Pangle({(0,0,0):F(1)},n0)==(F(1,2),F(0))
L=F(json.loads(Path('anchor.json').read_text())['lower']);assert L==F(R['E0_lower'])<=E<F(-5,2)
delta=(E-L)/(F(-5,2)-L);q=F(R['trace_distance_upper'])
assert (q-F(1,10**12))**2<=delta<q*q
def floor(x,g):return F(x*g//1,g)
assert [floor(cos-2*q,10**9),-floor(-cos-2*q,10**9)]==list(map(F,R['cos_ground_interval']))
assert [floor(plo-q,10**9),-floor(-phi-q,10**9)]==list(map(F,R['obtuse_ground_interval']))
raw=Path('He_q0_s0_none.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='2c7361465083b2f452f5d00c21baf45e96df6a99'
D0=json.loads(raw);assert D0['instance_id']=='Atom/He_q0_s0_none' and D0['n_electrons']==2 and D0['params']==dict(element='He',Z=2,charge=0,N_up=1,N_dn=1,basis='none')
print('first derivative kinetic form independent exact',E)
print('independent normalization exact',N)
print('alternate angular boundary recurrence exact same A,B:',aa,bb)
print('direct rational geometric X series exact archived bracket contains',float(Xlo),float(Xhi))
print('all archived angular outputs and both isotropic controls exact PASS')
print('cos interval',R['cos_ground_interval'],'obtuse interval',R['obtuse_ground_interval'])
