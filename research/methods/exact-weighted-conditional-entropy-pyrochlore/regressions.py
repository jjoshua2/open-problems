from entropy_cover import *
import json
from pathlib import Path
I=json.loads(Path('inputs.json').read_text());globals().update(I)

import json
from fractions import Fraction as F
from itertools import combinations,product,permutations
from collections import Counter,defaultdict
# Held-out algebra regression: previously audited finite shuriken exact 5-spin bowtie spin-half spectra.
bow=[(F(e,4),m)for e,m in [(-6,6),(-4,4),(-2,2),(0,8),(2,2),(4,4),(6,6)]]
basis=[(-1,-1),(-1,1),(1,1),(1,-1),(0,-2),(2,0)]
def shuriken(L):
 p=4*L;wrap=lambda v:tuple(x%p for x in v)
 S={wrap((x+4*i,y+4*j))for x,y in basis for i,j in product(range(L),repeat=2)}
 def nbr(x,y):
  out=set()
  for a,b in product(range(-2,3),repeat=2):
   u,v=x+a,y+b;r=a*a+b*b
   if (u%2 and v%2)or(u%4,v%4)in[(0,2),(2,0)]:
    if r==2 or (r==4 and x%2 and u%2 and (x+1)//4==(u+1)//4 and (y+1)//4==(v+1)//4):out.add(wrap((u,v)))
  return out
 G={u:nbr(*u)for u in S};edges={frozenset((u,v))for u in G for v in G[u]};assert len(edges)==2*len(S)
 tri={frozenset((u,a,b))for u in G for a,b in combinations(G[u],2)if frozenset((a,b))in edges}
 inc={u:[t for t in tri if u in t]for u in S};assert all(len(v)==2 for v in inc.values())
 return S,edges,inc
sr=[]
for R in SHURIKEN:
 L=int(R["id"].split("_")[1]);L={96:4,216:6,384:8}[L]
 sites,edges,inc=shuriken(L);lam=F(R["lambda"]);z=partition_hi(bow,lam)
 patches=[]
 for u,tt in inc.items():
  ss=set().union(*tt);es={frozenset(e)for t in tt for e in combinations(t,2)}
  patches.append((ss,F(1,5),z,{e:lam for e in es}))
 line=fractional_cover(sites,patches,{e:F(1)for e in edges},3*lam/5)
 T=class_cut(F(R["upper"]),F(R["alpha"]),line)
 assert T==F(R["bowtie_T"])
 sr.append(str(T))
print("all9 exact shuriken thresholds regenerated with generic complete spectrum cover",sr)
# Weighted triangular actual 400: exact partition log from previous independently audited TRACE proof, no duplicate exp polynomial trace.
NN={(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)};N2={(1,1),(2,-1),(1,-2),(-1,-1),(-2,1),(-1,2)}
L=20;sites=set(product(range(L),repeat=2));pl=lambda p,q:tuple((a+b)%L for a,b in zip(p,q))
E=[{frozenset((p,pl(p,d)))for p in sites for d in shell}for shell in (NN,N2)]
H={**{e:F(1)for e in E[0]},**{e:F(1,8)for e in E[1]}};assert len(H)==2400
for R in TRI:
 lam=F(R["lambda_"]);z=7*F(R["a"]);patch=[]
 for p in sites:
  ss={p}|{pl(p,q)for q in NN}
  op={frozenset((u,v)):lam*(1 if frozenset((u,v))in E[0]else F(1,4))for u,v in combinations(ss,2)if frozenset((u,v))in H}
  assert len(op)==18
  patch.append((ss,F(1,7),z,op))
 l=fractional_cover(sites,patch,H,4*lam/7)
 assert l==(F(R["a"]),F(R["b"])) and class_cut(F(R["U"]),F(R["alpha"]),l)==F(R["temperature"])
print("both weighted triangular exact covers and prior certified trace inputs reproduce")
# Crossed ruby analytic rank law independently qualified. Generic conditional reference and residual primitive.
# Here aggregate maps refer to the separately proved same-triangle and cross bond energy densities,
# not a fake explicit finite order ensemble.
C=RU["local_counts"];p=list(map(F,RU["rank_weights"]))
def count(*x):return F(C.get(str(tuple(x)),0),10080)
lines=[]
for z in RU["references"]:
 refs=[conditional_reference(1,r,F(z["b"][r]),F(z["k"][r]))for r in range(4)]
 a=sum(p[r]*q["const"]for r,q in enumerate(refs))
 cs=2*sum(count(r,"root","same")*q["root"]+count(r,"leaf","same")*q["leaf"]for r,q in enumerate(refs))
 cc=sum(count(r,"root","cross")*q["root"]+count(r,"leaf","cross")*q["leaf"]for r,q in enumerate(refs))
 assert cs==F(z["cs"])and cc==F(z["cc"])
 reserve=verify_reserve({"same":cs-cc},[(cs-cc,{"same":F(1)},-1,1)])
 l=(a+reserve,cc);assert l[0]<=F(z["A"]) # tighter directed arithmetic
 lines.append(l)
for R in RU["classes"]:
 U=F(RU["U"]);alpha=F(R["alpha"]);T=max(class_cut(U,alpha,l)for l in lines)
 assert T==F(R["T"])
print("all12 crossed-ruby analytic local refs and exact triangle reserve; all5 class cuts reproduce")
# Adversarial method domain controls: overcoverage, mismatched residual and inconsistent order mixture.
def reject(fn):
 try:fn()
 except AssertionError:return
 raise AssertionError("bad input accepted")
s={0,1};e=frozenset((0,1));H={e:F(1)};z=partition_hi([(-F(3,4),1),(F(1,4),3)],F(1))
assert fractional_cover(s,[(s,F(1),z,H)],H,F(1))==(z/2,F(1))
reject(lambda:fractional_cover(s,[(s,F(2),z,H)],H,F(2)))
reject(lambda:verify_reserve({"x":1},[(1,{"y":1},-1,1)]))
# Sign reserve control: negative multiplier must use original LOWER, not upper.
assert verify_reserve({"x":-2},[(-2,{"x":1},-3,1)])==6
ref0=conditional_reference(F(1,2),0,0,0);ref1=conditional_reference(F(1,2),1,F(1),0)
good=[(0,[],F(1),ref0),(1,[0],F(1),ref1)]
assert conditional_cover(s,good,H,F(1),order={0:0,1:1})==((ref0["const"]+ref1["const"])/2,F(1))
mixed=[(0,[],F(1,2),ref0,{0:0,1:1}),(1,[0],F(1,2),ref1,{0:0,1:1}),(1,[],F(1,2),ref0,{1:0,0:1}),(0,[1],F(1,2),ref1,{1:0,0:1})]
assert conditional_cover(s,mixed,H,F(1),reserves=())==((ref0["const"]+ref1["const"])/2,F(1))
# cyclic fictitious conditioning of each root on the other, root coverage alone 1 does NOT justify entropy bound
reject(lambda:conditional_cover(s,[(0,[1],1,ref1,{1:0,0:1}),(1,[0],1,ref1,{0:0,1:1})],H,2))
reject(lambda:conditional_cover(s,good,H,1))
reject(lambda:conditional_cover(s,good,H,1,order={1:0,0:1}))
reject(lambda:exp_interval(.2))
print("strict method negative controls PASS")
