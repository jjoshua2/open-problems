
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json
p=Path("qmbl_holstein_dilute_observables_verified")
# Distinct exact pi identity atan(1/2)+atan(1/3)=pi/4.
def atan_alt(x,N=128):
 s=sum((-1)**k*x**(2*k+1)/(2*k+1)for k in range(N))
 t=s+(-1)**N*x**(2*N+1)/(2*N+1)
 return min(s,t),max(s,t)
A=atan_alt(F(1,2));B=atan_alt(F(1,3));scale=10**36
def floor(x):return F((x*scale)//1,scale)
def ceil(x):return -floor(-x)
pl=floor(4*(A[0]+B[0]));ph=ceil(4*(A[1]+B[1]));assert pl<ph
# alternate Taylor degree 70 cosine or71 sine; radius Lipschitz.
def trig(q,sin=False):
 l=min(q*pl,q*ph);h=max(q*pl,q*ph);x=(l+h)/2;r=(h-l)/2
 deg=71 if sin else 70
 s=sum((-1)**k*x**(2*k+(1 if sin else 0))/factorial(2*k+(1 if sin else 0))for k in range(36))
 e=abs(x)**(deg+1)/factorial(deg+1)+r
 return floor(s-e),ceil(s+e)
M=256;mu=F(-1439,1000);n=F(1,2)
ends=[trig(F(2*i-M,M))for i in range(M+1)]
si=trig(F(1,M),True);sinc=(si[0]*M/ph,si[1]*M/pl);assert 0<sinc[0]<=sinc[1]<1
from collections import Counter
av=[trig(F(2*i+1-M,M))for i in range(M)]
cosav=[(min(u*v for u in z for v in sinc),max(u*v for u in z for v in sinc))for z in av]
ext=[(min(a[0],b[0]),max(a[1],b[1]))for a,b in zip(ends,ends[1:])]
# exploit transpose symmetry only, each cell integral average exact bounds.
total=F(0);counts=Counter()
for i in range(M):
 for j in range(i,M):
  mult=1 if i==j else 2
  lo=-2*(ext[i][1]+ext[j][1])-mu;hi=-2*(ext[i][0]+ext[j][0])-mu
  if lo>=0:counts["empty"]+=mult
  elif hi<=0:total+=mult*(-2*(cosav[i][1]+cosav[j][1])-mu);counts["full"]+=mult
  else:total+=mult*lo;counts["cross"]+=mult
K=mu*n+2*total/M**2;Kq=F(-65665911,50000000);Kh=F(-81056947,50000000)
assert K>=Kq and -16/pl**2>=Kh and -8/pl**2>=F(-405284735,500000000)
print("ALT kinetic",dict(counts),"quarter",float(K),"margin",float(K-Kq),"half",float(-16/pl**2),"sat half",float(-8/pl**2),flush=True)
# imported independently audited upper proof endpoints, verify exact outward round.
params=[(F(1,2),F(1),Kq,F(-1905477301430828039,1152921504606846976),F(-1652738103,10**9)),
        (F(1),F(7,10),Kh,F(-164524496372557158242993,75557863725914323419136),F(-2177463579,10**9))]
for n,g,K,raw,U in params:
 assert raw<=U and F(-((-raw*10**9)//1),10**9)==U
 r=next(x for x in json.loads((p/"observables.json").read_text())if F(x["n"])==n)
 delta=K-g*g*n*n-U;assert delta==F(r["strict_gap"])>0
 B=delta/g**2;C=-delta/(2*g)
 assert B==F(r["uncorrelated_requires_static_variance_at_least"]) and C==F(r["uniform_state_connected_covariance_upper"])
 for x,d0,v,k in [(F(r["uniform_state_displaced_phonon_number_strict_lower"]),delta,n*(2-n),"P"),(F(r["phonon_number_strict_lower"]),K-U,2*n,"Nb")]:
  # quadratic Q(y)=(d0+y)^2−4g²vy; derivative max on [0,x]<0.
  assert x>0 and d0>0 and 2*(d0+x)-4*g*g*v<0
  assert (d0+x)**2-4*g*g*v*x>0
  # next grid point check optional: sharp 1e-7 floor
  z=x+F(1,10**7);assert (d0+z)**2-4*g*g*v*z<=0
  print("ALT root exclusion",n,k,x,"residual",(d0+x)**2-4*g*g*v*x,flush=True)
 D=max(F(0),(K-g*g*n-U)/(2*g*g));assert D==F(r["doublon_floor"]) and n-2*D==F(r["local_spin_moment_ceiling"])
 sat=(F(-405284735,500000000)if n==F(1,2)else F(0))-g*g*n;assert sat==F(r["saturated_spin_lower"]) and sat-U==F(r["saturated_spin_gap"])>0
 print("ALT observable exact",n,"delta",delta,"B",B,"C",C,"D",D,"moment cap",n-2*D,"saturated gap",sat-U,flush=True)
