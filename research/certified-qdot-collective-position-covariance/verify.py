from fractions import Fraction as F
from math import isqrt
import json,sys
from functools import lru_cache
from pathlib import Path
G=10**60
def fl(x,g=G):return F((x*g).numerator//(x*g).denominator,g)
def ce(x,g=G):return -fl(-x,g)
def sqrtup(x):
 z=x*G**2;return F(isqrt(z.numerator//z.denominator)+1,G)
@lru_cache(None)
def expminus(x):
 # Exact signed Taylor remainder, even 300 upper and odd301 lower.
 assert 0<=x<=100
 t=F(1);s=t
 for k in range(1,301):t*=-x/k;s+=t
 return fl(s-t*x/301),ce(s)
def shell(n):
 e=0;k=1
 while n:
  m=min(n,k);e+=k*m;n-=m;k+=1
 return e
def run(I,R,S):
 out=[]
 for src in S:
  id=src['id'];t=next(x for x in I['targets']if x['id']==id);r=next(x for x in R['rows']if x['id']==id);p=src['params'];N=t['n'];w=F(t['w'])
  assert N==t['a']+t['b'] and p['N_up']==t['a'] and p['N_dn']==t['b'] and F(str(p['omega']))==w
  assert src['sha']==src['live']==next(x['sha']for x in I['sources']if x['id']==id)
  A=shell(t['a'])+shell(t['b'])-1;D=2*(N-1);ell=A-(N-1);assert ell>=0 and ell+(D-2)//2==A-1 and A>1
  lo,hi=map(F,r['radius2']);Cl,Cu=map(F,r['C']);L,U=map(F,r['E']);assert L==F(t['l']) and U==F(t['u'])
  c=w/(N-1);M=N*(N-1)//2
  # Two virial expressions for relative kinetic.
  Tr=min((w*w*N*hi-Cl-w)/2,F(3,2)*w*w*N*hi-L-w/2);assert Tr>0
  # Dimensionless inverse radial moments.
  m2=2*Tr/((A-1)**2*c)
  m1C=sqrtup(N*Cu*Cu/(M**3*c));m1=min(m1C,sqrtup(m2))
  eL,eU=expminus(F(1));coul_only=m1C*sqrtup(eU/2);coul=m1*sqrtup(eU/2);hardy=m2*eU
  basic=min(F(1),coul,hardy)
  # Exact affine support line majorant of y² exp(−y²), from tangent y∈[1/√2,1].
  best=(basic,'single')
  for k in range(708,1001):
   y=F(k,1000);assert F(1,2)<=y*y<=1
   e=expminus(y*y)[1];aa=y*y*(2*y*y-1)*e;bb=2*y*(1-y*y)*e
   assert aa>=0 and bb>=0
   best=min(best,(aa*m2+bb*m1,str(y)))
  S_hi=N*hi-1/w;assert S_hi>0
  upper=1-max(F(0),expminus(c*S_hi)[0])
  lower=1-best[0];assert 0<=lower<=upper<=1
  free=1-F(N-1,N)**A
  cov=(1/w-hi)/(N-1),(1/w-lo)/(N-1);covfree=(1/w-F(A+1,N*w))/(N-1)
  # All-ground virial and noninteracting shell bound H0≥(A+1)w also imply this universal strict upper.
  cov2=covfree-Cl/(2*w*w*N*(N-1))
  cov=(cov[0],min(cov[1],cov2));assert cov[0]<=cov[1]<covfree
  row=dict(id=id,A=A,ell_min=ell,m1_upper=str(m1),m2_upper=str(m2),C_only_lower=str(fl(max(F(0),1-coul_only),10**12)),C_Cauchy_lower=str(fl(max(F(0),1-coul),10**12)),Hardy_only_lower=str(fl(max(F(0),1-hardy),10**12)),single_best_lower=str(fl(1-basic,10**12)),joint_lower=str(fl(lower,10**12)),joint_tangent=best[1],upper=str(ce(upper,10**12)),free_global_probability=str(free),free_probability_exceeded=lower>free,covariance=[str(fl(cov[0],10**12)),str(ce(cov[1],10**12))],free_covariance=str(covfree),proved_more_negative=str(fl(covfree-cov[1],10**12)))
  out.append(row)
 return out
if __name__=='__main__':
 I,R,S=[json.loads(Path(x).read_bytes())for x in sys.argv[1:4]]
 print(json.dumps(run(I,R,S),indent=2,sort_keys=True))
