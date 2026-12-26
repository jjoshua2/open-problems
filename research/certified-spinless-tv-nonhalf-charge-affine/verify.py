import json,sys,time,resource
from fractions import Fraction as F
from math import floor,isqrt
from itertools import product,combinations
from collections import Counter
import numpy as np
from scipy.linalg import cholesky,eigvalsh
L=6;N=L*L;NF=13;TYPES=[(0,1),(0,2),(1,1),(1,2),(2,2)]
def dtype(e,X,Lp=None):
 a,b=e;dx=abs(a%X-b%X);dy=abs(a//X-b//X)
 if Lp:dx=min(dx,Lp-dx);dy=min(dy,Lp-dy)
 return tuple(sorted((dx,dy)))
def coverage(w):
 X,Y,V,q,mu=(w[k]for k in ('X','Y','V','q','mu'));M=X*Y;Q=2*M-X-Y
 assert (X,Y)==(3,3) and V in (1,10) and q==100000
 C=Counter()
 for tx,ty,rot in product(range(L),range(L),range(2)):
  def phys(i):
   x,y=i%X,i//X
   if rot:x,y=y,x
   return ((ty+y)%L)*L+(tx+x)%L
  assert len({phys(i)for i in range(M)})==M
  for k,h,z,c in w['coeff']:
   assert type(c)is int and len(set(h+z))==len(h)+len(z) and all(0<=i<M for i in h+z)
   if k=='K':assert len(h)==2 and tuple(h)==tuple(sorted(h)) and dtype(h,X)in TYPES and (not z or (len(z)==1 and dtype(h,X)==(0,1)))
   else:assert k=='D' and not h and len(z)in(1,2,3)
   C[k,tuple(sorted(map(phys,h))),tuple(sorted(map(phys,z)))]+=c
 target={};coeff=[]
 for typ in TYPES:
  mult=1 if typ[0]==0 or typ[0]==typ[1]else 2
  ed=[e for e in combinations(range(N),2)if dtype(e,L,L)==typ]
  assert len(ed)==2*N*mult
  local=sum(c for k,h,z,c in w['coeff']if k=='K' and not z and dtype(h,X)==typ);g=F(local,mult);assert g.denominator==1
  target.update({('K',e,()):g for e in ed});coeff.append(g/(q*Q))
  if typ==(0,1):target.update({('D',(),e):q*Q*V for e in ed})
 for i in range(N):target['D',(),(i,)]=2*M*mu
 assert {k:v for k,v in C.items()if v}=={k:v for k,v in target.items()if v}
 print('coverage',V,len(C),'coeff',list(map(str,coeff)),'number coeff',2*M*mu,flush=True)
 return coeff,Q
def free(coeff):
 rem=[1-coeff[0],*(-x for x in coeff[1:])]
 cos=list(map(F,[1,'1/2','-1/2',-1,'-1/2','1/2']))
 es=[]
 for x,y in product(range(L),repeat=2):
  e=F(0)
  for t,c in zip(TYPES,rem):
   sh={(sx*i,sy*j)for i,j in {t,t[::-1]}for sx in(-1,1)for sy in(-1,1)}
   e-=c*sum(cos[(x*i+y*j)%L]for i,j in sh)
  es.append(e)
 assert len(es)==N and sum(es)==0
 return sum(sorted(es)[:NF],F(0))/N
def local(w,n):
 M=w['X']*w['Y'];st=[sum(1<<i for i in p)for p in combinations(range(M),n)];ix={s:i for i,s in enumerate(st)};A=np.zeros((len(st),len(st)),np.int64)
 assert sum(abs(c)for k,h,z,c in w['coeff'])<2**48
 for k,h,z,c in w['coeff']:
  mask=sum(1<<i for i in z)
  for a,s in enumerate(st):
   if s&mask!=mask:continue
   if k=='D':A[a,a]+=c;continue
   i,j=h
   if ((s>>i)^(s>>j))&1:
    b=s;u,v=(i,j)if s>>j&1 else(j,i)
    sign=(-1)**((b&((1<<v)-1)).bit_count());b^=1<<v;sign*=(-1)**((b&((1<<u)-1)).bit_count());b|=1<<u
    A[ix[b],a]-=c*sign
 assert np.array_equal(A,A.T)
 return A
def exact(A,b):
 n=len(A);C=A.copy();C[np.diag_indices(n)]-=b
 mx=int(np.max(abs(C)));scale=min(10000,isqrt((2**50-1)//max(mx,1)));assert mx*scale**2<2**52
 R=np.rint(cholesky(C.astype(float)-100*np.eye(n),lower=True,check_finite=False)*scale).astype(np.int64)
 norms=[sum(int(v)**2 for v in row)for row in R];assert max(norms)<2**53
 # exact integer Gram via literal Python ints, dimension ≤126
 D=np.empty_like(C)
 for i in range(n):
  for j in range(n):
   D[i,j]=int(C[i,j])*scale**2-sum(int(a)*int(b)for a,b in zip(R[i],R[j]))
 assert np.array_equal(D,D.T)
 margin=min(2*int(D[i,i])-sum(abs(int(v))for v in D[i])for i in range(n))
 assert margin>0
 return margin
def run(w):
 coeff,Q=coverage(w);M=w['X']*w['Y'];V=w['V'];q=w['q'];mu=w['mu'];B=w.get('B');out=[];marg=[]
 for n in range(M+1):
  A=local(w,n);a=int(floor(eigvalsh(A.astype(float),subset_by_index=[0,0])[0]))-1000 if B is None else B[n]
  margin=exact(A,a);out.append(a);marg.append(margin);print('block',V,n,len(A),a,margin,flush=True)
 ef=free(coeff);pen=F(2*M*mu*NF,q*Q*N)
 e=F(2*min(out),q*Q)+ef-pen
 print('RESULT',json.dumps(dict(V=V,B=out,free=str(ef),penalty=str(pen),site_lower=str(e),total=str(e*N),float=float(e),minimum_margin=min(marg)),separators=(',',':')),flush=True)
if __name__=='__main__':
 for w in json.load(sys.stdin):run(w)
