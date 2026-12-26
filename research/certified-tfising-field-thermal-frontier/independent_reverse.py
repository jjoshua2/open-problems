from fractions import Fraction as F
from itertools import product,combinations
from math import comb,ceil,factorial
from collections import defaultdict
from pathlib import Path
import json,hashlib
D=Path("qmbl_tfising_field_frontier")
import sys
tag=sys.argv[1]; a=json.loads((D/("rows_"+tag+".json")).read_text()); witness=json.loads((D/("witness_"+tag+".json")).read_text())
# Independent coordinate bit order y-major; alternative orbit representatives maximal.
X,Y=3,4;n=X*Y;dim=1<<n;h=F(a["h"]);q=h.denominator;hn=h.numerator;mask=dim-1
E=[(y*X+x,y*X+x+1)for y in range(Y)for x in range(X-1)]+[(y*X+x,(y+1)*X+x)for y in range(Y-1)for x in range(X)]
deg=[4-sum(i in e for e in E)for i in range(n)];roots=[X+1,2*X+1]
assert len(E)==17 and sum(deg)==14
def z(t,i):return 1-2*((t>>i)&1)
def act(t,g):
 f,rx,ry=g
 return sum(((t>>(y*X+x))&1)<<((Y-1-y if ry else y)*X+(X-1-x if rx else x))for x,y in product(range(X),range(Y)))^(mask if f else 0)
G=list(product(range(2),repeat=3))
orbits=[];remaining=set(range(dim))
while remaining:
 t=max(remaining);orb=[act(t,g)for g in G];remaining.difference_update(orb);orbits.append((t,orb))
def rep(c):
 basis=[];idx={};sg={}
 for t,orb in orbits:
  o={};ok=True
  for g,u in zip(G,orb):
   s=(-1)**sum(x*y for x,y in zip(g,c))
   if u in o and o[u]!=s:ok=False;break
   o[u]=s
  if not ok:continue
  j=len(basis);basis.append((t,len(o)))
  for u,s in o.items():idx[u]=j;sg[u]=s
 return basis,idx,sg
def direct_row(t,idx,sg):
 v=defaultdict(int);diag=q*(17+sum(z(t,i)*z(t,j)for i,j in E))
 if t in idx:v[idx[t]]+=diag*sg[t]
 for i in range(n):
  u=t^(1<<i)
  if u in idx:v[idx[u]]+=hn*sg[u]
 return {i:s for i,s in v.items()if s}
weight=0;Bint=a["Bint"];Babs=34*q+12*hn;dims=[]
# Literal all-state Collatz, independent y-major geometry and author x-major minimum representatives.
def to_x(t):return sum(((t>>(y*X+x))&1)<<(x*Y+y)for x,y in product(range(X),range(Y)))
canon=[min(to_x(act(t,g))for g in G)for t in range(dim)]
pp=dict(zip(sorted(set(canon)),witness["p"]));assert len(pp)==len(witness["p"])and min(pp.values())>0
p=[pp[x]for x in canon]
mx=max(F(q*(17+sum(z(t,i)*z(t,j)for i,j in E))*p[t]+hn*sum(p[t^(1<<i)]for i in range(n)),p[t])for t in range(dim))
assert mx==F(witness["collatz_upper"])==F(a["collatz"]) and Bint==ceil(mx)<=Babs
print("literal all4096 Collatz PASS",h,Bint,Babs,flush=True)
for c in product(range(2),repeat=2):
 rp=[rep((f,*c))for f in range(2)]
 dims.append([list(c),len(rp[0][0]),len(rp[1][0])])
 for f,(basis,idx,sg) in enumerate(rp):
  actual=[direct_row(t,idx,sg)for t,size in basis]
  assert all(sum(map(abs,r.values()))<=Babs for r in actual)
  # exact intertwiner A V = V T in every full physical row, including incompatible zero rows
  for t in range(dim):
   rr=direct_row(t,idx,sg)
   zz={j:s*sg[t]for j,s in actual[idx[t]].items()}if t in idx else {}
   assert rr==zz
  # diagonal odd root/weighted boundary must vanish on omitted counterpart; verify every state including sign transforms.
  cb,ci,cs=rp[1-f]
  for t in range(dim):
   w=sum(deg[i]*z(t,i)for i in range(n));root=sum(z(t,i)for i in roots)
   if t not in idx:continue
   j=idx[t];ref,size=basis[j]
   if ref not in ci:
    assert w==root==0;continue
   jj=ci[ref];assert cb[jj][1]==size
   assert t in ci and ci[t]==jj
   assert w*sg[t]==sum(deg[i]*z(ref,i)for i in range(n))*cs[t]
   assert root*sg[t]==sum(z(ref,i)for i in roots)*cs[t]
  if f==0:weight+=sum(abs(sum(z(t,i)for i in roots))for t,size in basis if t in ci)
print("independent maximum-rep row intertwiner all",dims,"trace weight",weight,flush=True)
assert dims==a["blocks"] and weight==2048 and sum(x[1]+x[2]for x in dims)==dim

# Alternate max-representative, opposite parity insertion and ceiling (not floor).
import numpy as np
S0=a["scale"];S=S0//2;M=a["M"];eps=F(3*a["dmax"],S);eps0=F(a["eps"])
assert Babs*4*S<2**63 and 8*S<2**63 and 14*4*S<2**63
assert 3*F(3*M+1,2)*eps<1 and eps0==F(3*a["dmax"],S0)
def make_left(basis,ix,sg):
 rows=[direct_row(t,ix,sg)for t,size in basis]
 K=max(map(len,rows));js=np.zeros((K,len(rows)),dtype=np.int64);vs=np.zeros_like(js)
 for i,row in enumerate(rows):
  for k,(j,v) in enumerate(sorted(row.items())):js[k,i]=j;vs[k,i]=v
 def left(A):
  ans=np.zeros((len(rows),A.shape[1]),dtype=np.int64)
  for j,v in zip(js,vs):ans+=v[:,None]*A[j,:]
  return -((-ans)//Bint)
 return left
zz=[0]*(M+1);dd=[0]*(M+1)
for c in product(range(2),repeat=2):
 # opposite orientation D_even <- odd
 b0,ix0,sg0=rep((0,*c));b1,ix1,sg1=rep((1,*c))
 l0,l1=make_left(b0,ix0,sg0),make_left(b1,ix1,sg1)
 A=np.eye(len(b1),dtype=np.int64)*S;C=np.eye(len(b0),dtype=np.int64)*S;D0=np.zeros((len(b0),len(b1)),dtype=np.int64)
 jj=np.array([ix1.get(t,0)for t,size in b0]);ww=np.array([sum(deg[i]*z(t,i)for i in range(n))*sg1.get(t,0)for t,size in b0],dtype=np.int64)
 i0=np.array([i for i,(t,size) in enumerate(b0)if t in ix1]);i1=np.array([ix1[b0[i][0]]for i in i0]);rw=np.array([sum(z(b0[i][0],j)for j in roots)for i in i0],dtype=np.int64)
 zz[0]+=sum(map(int,np.diag(A)))+sum(map(int,np.diag(C)))
 for k in range(1,M+1):
  L=l0(D0);V=-((-(ww[:,None]*A[jj,:]))//14)
  D0=L-((L-V)//k)
  A=l1(A);C=l0(C)
  assert max(np.max(np.abs(A)),np.max(np.abs(C)),np.max(np.abs(D0)),np.max(np.abs(L)),np.max(np.abs(V)))<4*S
  zz[k]+=sum(map(int,np.diag(A)))+sum(map(int,np.diag(C)));dd[k]+=sum(map(int,rw*D0[i0,i1]))
 print("alternate ceil reversed block",c,len(b0),len(b1),flush=True)
assert zz[0]==dim*S and dd[0]==0
for k in range(M+1):
 assert abs(F(zz[k],dim*S)-F(a["partition_trace"][k],dim*S0))<=k*(eps+eps0)
 if k:
  assert abs(F(dd[k],dim*S)-F(a["cross_trace"][k],dim*S0))<=F(3*k+1,2)*(eps+eps0)
 else:assert dd[k]==0==a["cross_trace"][k]
print("all",M+1,"alternate ceiling/reversed parity directed trace intervals overlap exactly",h,flush=True)
