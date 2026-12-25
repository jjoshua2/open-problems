import math,json,itertools
from fractions import Fraction as F
from pathlib import Path
import exact_generic as source
S=10**16
def iv(x):
 x=F(x)*S;return math.floor(x),math.ceil(x)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 t=[u*v for u in a for v in b];return min(t)//S,-(-max(t)//S)
def div(a,b):
 assert b[0]>0;t=[F(u*S,v)for u in a for v in b];return math.floor(min(t)),math.ceil(max(t))
def atan(d,N):
 a=sum(F((-1)**k,(2*k+1)*d**(2*k+1))for k in range(N))
 b=a+F((-1)**N,(2*N+1)*d**(2*N+1))
 return math.floor(min(a,b)*S),math.ceil(max(a,b)*S)
PI=sub(mul(iv(16),atan(5,48)),mul(iv(4),atan(239,24)))
def series(x,sinc=False):
 # Exact rational fixed-point interval series and alternating-tail enclosure.
 a=iv(1);term=a;xx=mul(x,x);den=lambda k:iv((2*k)*(2*k+1)if sinc else (2*k)*(2*k-1))
 for k in range(1,31):
  term=neg(div(mul(term,xx),den(k)));a=add(a,term)
 tail=neg(div(mul(term,xx),den(31)));err=max(abs(v)for v in tail)
 return a[0]-err,a[1]+err
def check(rec,R):
 n=F(rec['n']);M=rec['M'];a=rec['a'];T=rec['t'];tg=rec['spinor_grid']
 assert len(a)==len(T)==M and all(len(v)==k for k,v in zip(a,T)) and sum(a)==n*M*M/2
 assert all(a[i]+a[M-1-i]<=M for i in range(M))
 # Exact reflected cell mapping and k+Q shift, no double occupancy of momentum pairs.
 occ={(i,j)for i in range(M)for j in range(a[i])}
 C={((2*M-1-i)if x else i,(2*M-1-j)if y else j)for i,j in occ for x,y in itertools.product((0,1),repeat=2)}
 assert len(C)==n*(2*M)**2/2 and not C&{((i+M)%(2*M),(j+M)%(2*M))for i,j in C}
 # At refined AP L=2M*r, each cell contains r² momenta, pair shift exactly M*r.
 # An index i maps to floor(i/r), reflection 2M-1-cell; shift by M toggles cell modulo2M. Check actual refinements for r=2,3.
 for r in (2,3):
  L=2*M*r
  assert all(((i+L//2)%L)//r==((i//r+M)%(2*M))and (L-1-i)//r==2*M-1-i//r for i in range(L))
  assert F(len(C)*r*r,L*L)==n/2
 A=[]
 ss=[series(mul(PI,iv(F(r,2*M))),True)for r in range(R+1)]
 for i in range(M):
  row=[]
  for r in range(R+1):
   z=F(r*(2*i+1),2*M)%2;z=min(z,2-z)
   row.append(div(mul(series(mul(PI,iv(z))),ss[r]),iv(M)))
  A.append(row)
 out={k:[iv(0),iv(0)]for k in itertools.product(range(R+1),repeat=2)}
 # Integrate diagonal and interference independently by sign-expanding normalized spinors.
 nonzero=any(any(x)for x in T)
 if not nonzero:
  B=[[iv(0)]*(R+1)]
  for w in A:B.append([add(x,y)for x,y in zip(B[-1],w)])
  for r,s in out:
   for i in range(M):out[r,s][0]=add(out[r,s][0],mul(A[i][r],B[a[i]][s]))
 else:
  for i,j in occ:
   t=F(T[i][j],tg);u=(1-t*t)/(1+t*t);v=2*t/(1+t*t);assert u*u+v*v==1
   for r,s in out:
    diag=u*u+(-1)**(r+s)*v*v
    stag=u*v*(1+(-1)**(r+s))
    w=mul(A[i][r],A[j][s]);out[r,s][0]=add(out[r,s][0],mul(w,iv(diag)));out[r,s][1]=add(out[r,s][1],mul(w,iv(stag)))
 ref=source.cov(rec,R)
 for k,l in out.items():
  for (lo,hi),v in zip(l,ref[k]):
   assert F(lo,S)<=F(v.h,source.S) and F(v.l,source.S)<=F(hi,S),(k,lo,hi,v)
 print('INDEPENDENT covariance PASS',n,M,'cells',len(C),'refinements2,3','36 pairs max interval width',max(F(v[1]-v[0],S)for pair in out.values()for v in pair),flush=True)
for fn in ('occupation_3_4_400.json','occupation_4_5_400.json','occupation_7_8_80_D035.json'):check(json.load(open(fn)),5)
