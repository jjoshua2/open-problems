import sys
if len(sys.argv)==3:
 from pathlib import Path
 GROUND=Path(sys.argv[1]).read_text();EXPECTED=Path(sys.argv[2]).read_text()
from fractions import Fraction as F
from math import comb,isqrt,ceil
from collections import Counter
from itertools import product
import json
G=json.loads(GROUND)["rows"];O=json.loads(EXPECTED)
def ceilgrid(q,n):
 return F(ceil(q*n),n)
def log_interval(k):
 # alternate 64-term positive atanh with exact tail, then exact range reduction.
 def log12(q):
  z=(q-1)/(q+1);assert 0<=z<=F(1,3)
  a=2*sum((z**(2*j+1)/F(2*j+1)for j in range(64)),F(0))
  b=a+2*z**129/(129*(1-z*z))
  return a,b
 d=k.bit_length()-1;x=F(k,1<<d)
 l,h=log12(x);a,b=log12(F(2))
 return l+d*a,h+d*b
def sqrt_upper(x):
 q=10**20;k=isqrt((x.numerator*q*q)//x.denominator)
 lo=F(k,q);hi=F(k+1,q)
 assert lo*lo<=x<=hi*hi
 return hi
def sup(L,U,B):
 a=L-U
 if a<=0:return F(1),F(0),False
 if B==0:return F(0),1/a,True
 den=B+a*a;c=B/den
 if B>=3*a*a:k=2*B*a/(den*den)
 else:k=(a+sqrt_upper(den))/(2*den)
 return c,k,True
def all_real_check(a,B,k):
 if a<=0:return
 if B==0:assert k>=1/a;return
 den=B+a*a
 # Exact min of k*den*d²-B*d+k*den*B-B*a on interval [0,a].
 # This is the cross-multiplied inequality for c(U+t)-c(U), d=a-t.
 d=min(a,max(F(0),B/(2*k*den)))
 q=k*den*(B+d*d)-B*(a+d);assert q>=0
 # Beyond L, maximum slope at t=a; d=0 endpoint.
 assert k>=a/den
def fs(x):return str(x.numerator)+"/"+str(x.denominator)
D={}
for f in (25,28,32):
 dim=comb(64,f)**2;l,h=log_interval(dim)
 lu=ceilgrid(h,10**20)
 assert lu==ceilgrid(l,10**20)
 assert dim==int(O["dimensions"][str(f)]["D"]) and fs(lu)==O["dimensions"][str(f)]["log"]
 D[f]=lu
print("dimensions and alternate directed ln all3 exact")
out=[]
for a in G:
 L,U,B=map(F,[a["L"],a["upper"],a["B"]]);c,k,v=sup(L,U,B)
 assert c==F(a["cap"]);all_real_check(L-U,B,k)
 tmax=(1-c)/(k*D[a["f"]])if v and k else F(0)
 for t in ('1/100','1/40','1/20','1/10','1/5','1/2','1','2'):
  prob=min(F(1),c+k*F(t)*D[a["f"]])
  out.append(dict(id=a["id"],f=a["f"],U=a["U"],event=a["event"],T=t,ground=fs(c),slope=fs(k),thermal=fs(prob),outward=str(ceil(prob*10**9)),strict=prob<1,sufficient_T=fs(tmax)))
assert out==O["rows"]
print("exact 240 rows, all rational fields",Counter(a["strict"]for a in out),"ground nonpositive",sum(F(a["L"])<=F(a["upper"])for a in G))
# Additional exact global polynomial tests: B=0, critical equality, both branches, arbitrary rational a.
case=0
for a,B in product([F(1,16),F(1,3),F(1),F(7,5),F(12),F(51,2)], [F(0),F(1,100),F(1,2),F(1),F(3),F(17),F(44),F(128),F(1000)]):
 c,k,v=sup(a,F(0),B);assert v;all_real_check(a,B,k);case+=1
for a in [F(1,3),F(7,8),F(1),F(8)]:
 c,k,v=sup(a,F(0),3*a*a);assert k==3/(8*a);all_real_check(a,3*a*a,k);case+=1
for a in (F(0),F(-1,5),F(-100)):
 assert sup(a,F(0),F(0))==(F(1),F(0),False)
 print("nonpositive gap rejects",str(a))
print("all-real polynomial checks actual30 + synthetic",case,"including zero/equality")
assert (F(1,17)+F(1,5))/2>F(1,10) # c(E=0,2 | L4 B1) Jensen counterexample
print("nonconcave c(E) Jensen counterexample exact PASS")
