from fractions import Fraction as F
from itertools import product,combinations
from math import comb,ceil,factorial
from collections import defaultdict
from pathlib import Path
import json,hashlib
D=Path("qmbl_tfising_rect_thermal")
a=json.loads((D/"rows.json").read_text());b=json.loads((D/"tight.json").read_text())
# Independent coordinate bit order y-major; alternative orbit representatives maximal.
X,Y=3,4;n=X*Y;dim=1<<n;h=F("3.04438");q=h.denominator;hn=h.numerator;mask=dim-1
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
 v=defaultdict(int);diag=q*sum(z(t,i)*z(t,j)for i,j in E)
 if t in idx:v[idx[t]]+=diag*sg[t]
 for i in range(n):
  u=t^(1<<i)
  if u in idx:v[idx[u]]+=hn*sg[u]
 return {i:s for i,s in v.items()if s}
weight=0;Bint=17*q+12*hn;dims=[]
for c in product(range(2),repeat=2):
 rp=[rep((f,*c))for f in range(2)]
 dims.append([list(c),len(rp[0][0]),len(rp[1][0])])
 for f,(basis,idx,sg) in enumerate(rp):
  actual=[direct_row(t,idx,sg)for t,size in basis]
  assert all(sum(map(abs,r.values()))<=Bint for r in actual)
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
# Independent direct power-basis to Bernstein via x^k binomial ratio, no Horner basis transform.
B=F(Bint,q);M=a["M"];S=a["scale"];assert (Bint,str(B),M,S)==(a["Bint"],a["B"],137,2**41)
assert Bint*(S+3*M+3)<2**63 and 14*(S+3*M+3)<2**63 and M*(S+3*M+3)<2**63 and dim*2*(S+3*M+3)<2**63
z=[F(v,dim*S*factorial(k))for k,v in enumerate(a["partition_trace"])]
w=[F(v,dim*S*factorial(k))*F(k*14,B)for k,v in enumerate(a["cross_trace"])]
ez=[F(k,S*factorial(k))for k in range(M+1)]
# exact recurrence error from summed weighted errors; k=0 exactly zero
ed=[F(0)]
for k in range(1,M+1):
 ed.append((F(k-1)*ed[-1]+F(3*k-1,S))/k)
 assert ed[-1]==F(3*k+1,2*S)
ew=[ed[k]*F(weight,dim)*F(k*14,B)/factorial(k)for k in range(M+1)]
def tails(t):
 x=B/t;e=F(3)**ceil(x)
 return e*x**(M+1)/factorial(M+1),F(14,t)*e*x**M/factorial(M)
def evaluate(co,x):return sum(v*x**k for k,v in enumerate(co))
for r in b["points"]:
 t=F(r["T"]);x=B/t;Rz,Rw=tails(t)
 assert (str(Rz),str(Rw))==(r["Rz"],r["Rq"])
 Z,Q=evaluate(z,x),evaluate(w,x);A=evaluate(ez,x)+Rz;C=evaluate(ew,x)+Rw;assert Z>A
 vals=[i/j for i in(Q-C,Q+C)for j in(Z-A,Z+A)]
 assert [str(min(vals)),str(max(vals))]==r["q"]
 print("point",str(t),float(min(vals)),float(max(vals)),flush=True)
 if t==F("1.76"):assert min(vals)>1
 if t==F("1.765"):assert min(vals)<1<max(vals)
Rz,Rw=tails(F("1.77"))
for r in b["covers"]:
 t,c=F(r["Tmin"]),F(r["qU"]);x=B/t
 H=[c*(z[k]-ez[k])-(w[k]+ew[k])for k in range(M+1)];H[0]-=c*Rz+Rw
 coeff=[sum(H[k]*x**k*F(comb(i,k),comb(M,k))for k in range(i+1))for i in range(M+1)]
 assert min(coeff)>0 and str(min(coeff))==r["min_bernstein"]
 print("direct Bernstein continuous pass",str(t),str(c),flush=True)
print("all exact alternate orbit/rounding/continuous Bernstein checks PASS")
