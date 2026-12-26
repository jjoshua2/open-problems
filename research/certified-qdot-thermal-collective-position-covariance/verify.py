from fractions import Fraction as F
from math import comb,isqrt
from functools import lru_cache
import json,sys
from pathlib import Path
G=10**50
def fl(x,g=G):return F((x*g).numerator//(x*g).denominator,g)
def ce(x,g=G):return -fl(-x,g)
def sqrtup(x):
 z=x*G**2;return F(isqrt(z.numerator//z.denominator)+1,G)
@lru_cache(None)
def expminus(x):
 assert x>=0
 # Positive exp series at y∈[0,1], with explicit geometric tail, inverse and integer powers.
 m=max(1,(x.numerator+x.denominator-1)//x.denominator);y=x/m
 t=F(1);s=t
 for i in range(1,61):t*=y/i;s+=t
 u=s+t*y/61*F(62,61)
 return fl((1/u)**m),ce((1/s)**m)
def shell(n):
 e=0;k=1
 while n:
  m=min(n,k);e+=k*m;n-=m;k+=1
 return e
def last(n):
 k=1
 while k*(k+1)//2<n:k+=1
 return k
def halfcap(n):
 if not n:return 1
 k=last(n);return 2**k*3**(2*k+2)
@lru_cache(None)
def species(n,R):
 # Individual orbital generating function, not shell binomial DP.
 if not n:return [1]+[0]*R
 E=shell(n);cap=E+R;D=[[0]*(cap+1) for _ in range(n+1)];D[0][0]=1
 for l in range(1,cap-shell(n-1)+1):
  for _ in range(l):
   for j in range(n,0,-1):
    for k in range(l,cap+1):D[j][k]+=D[j-1][k-l]
 return D[n][E:E+R+1]
def free(a,b,qhi,R=30):
 x=species(a,R);y=species(b,R)
 C=[sum(x[i]*y[j-i] for i in range(j+1)) for j in range(R+1)]
 assert 0<qhi<F(1,2) and C[0]>0 and (2*qhi)*(R+2)<R+1
 tail=F(halfcap(a)*halfcap(b))*(R+1)*(2*qhi)**(R+1)
 return ce((sum(j*C[j]*qhi**j for j in range(1,R+1))+tail)/C[0]),C[0]
def run(I,R,S):
 out=[]
 for r in R['thermal']:
  id=r['id']
  if not any(id==s['id'] for s in S):continue
  s=next(x for x in S if x['id']==id);t=next(x for x in I['targets']if x['id']==id);N=t['n'];a,b=t['a'],t['b'];w=F(t['w']);A=shell(a)+shell(b)-1;M=N*(N-1)//2;z=F(r['betaomega'])
  assert s['sha']==s['live']==next(x['sha']for x in I['sources']if x['id']==id)
  assert (a,b,w)==(s['params']['N_up'],s['params']['N_dn'],F(str(s['params']['omega'])))
  qlo,qhi=expminus(z);Ylo=(1+qlo)/(1-qlo);Yhi=(1+qhi)/(1-qhi)
  Y0,Y1=map(F,r['COM_y']);assert Y0<=Yhi and Ylo<=Y1 # independent intervals intersect, use exact own COM
  c0=w/((N-1)*Yhi);c1=w/((N-1)*Ylo)
  lo,hi=map(F,r['rad2']);Cl,Cu=map(F,r['C']);S_hi=N*hi-Ylo/w;Tr=(w*w*S_hi-Cl)/2;assert Tr>0
  m2=2*Tr/((A-1)**2*c0);m1C=sqrtup(N*Cu*Cu/(M**3*c0));m1=min(m1C,sqrtup(m2))
  ep=expminus(F(1))[1];pureC=m1C*sqrtup(ep/2);cs=m1*sqrtup(ep/2);h=m2*ep;old=min(F(1),cs,h)
  best=(old,'single')
  for k in range(708,1001):
   y=F(k,1000);u=expminus(y*y)[1]
   alpha=y*y*(2*y*y-1)*u;beta=2*y*(1-y*y)*u
   assert alpha>=0 and beta>=0
   best=min(best,(alpha*m2+beta*m1,str(y)))
  l=1-best[0];u=1-expminus(c1*S_hi)[0];assert 0<=l<=u<=1
  cov=(Ylo/w-hi)/(N-1),(Yhi/w-lo)/(N-1)
  exc,deg=free(a,b,qhi);free_lo=(Ylo/w-(shell(a)+shell(b)+exc)/(N*w))/(N-1)
  # If actual upper strictly below conservative free lower, proves actual covariance enhanced.
  gap=free_lo-cov[1]
  pfree=1-F(N-1,N)**A; free_event=(max(F(0),pfree-exc),min(F(1),pfree+exc))
  out.append(dict(id=id,z=str(z),A=A,ell_min=A-(N-1),free_ground_degeneracy=deg,free_exc_upper=str(ce(exc,10**15)),covariance=[str(fl(cov[0],10**12)),str(ce(cov[1],10**12))],free_covariance_lower=str(fl(free_lo,10**12)),enhanced_gap_lower=str(fl(gap,10**12)),strict_enhanced=gap>0,free_event=[str(fl(free_event[0],10**12)),str(ce(free_event[1],10**12))],free_event_exceeded=l>free_event[1],free_event_lower_exceeds_actual_upper=free_event[0]>u,collective_event=[str(fl(l,10**12)),str(ce(u,10**12))],pure_C_lower=str(fl(max(F(0),1-pureC),10**12)),Hardy_only_lower=str(fl(max(F(0),1-h),10**12)),best_single_lower=str(fl(1-old,10**12)),joint_tangent=best[1]))
 return out
if __name__=='__main__':
 I,R,S=[json.loads(Path(x).read_text())for x in sys.argv[1:4]]
 print(json.dumps(run(I,R,S),indent=2,sort_keys=True))
