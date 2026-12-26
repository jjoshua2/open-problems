from fractions import Fraction as F
from math import factorial,comb,ceil
from pathlib import Path
import json
D=Path("qmbl_tfising_field_frontier")
targets=json.loads((D/"extensions.json").read_text())
def val(a,x):
 # independent forward recurrence powers, not author's Horner
 y=F(0);p=F(1)
 for v in a:y+=v*p;p*=x
 return y
def lower_bern(poly,x,g):
 # Exact Pascal triangle row update and independent scaled polynomial positive weights.
 n=len(poly)-1;den=[comb(n,k)for k in range(n+1)]
 mon=[];p=F(g)
 for v in poly:mon.append((v*p).__floor__());p*=x
 row=[1];m=None
 for i in range(n+1):
  z=sum((v*c)//d for v,c,d in zip(mon,row,den))
  m=z if m is None else min(m,z)
  row=[1]+[row[j-1]+row[j]for j in range(1,len(row))]+[1]
 return F(m,g)
countp=countc=expoint=excover=precision=fail=0
for fn in sorted(D.glob("rows_*.json")):
 r=json.loads(fn.read_text());h=F(r["h"]);B=F(r["B"]);S=r["scale"];M=r["M"];eps=F(r["eps"]);assert eps==F(3*r["dmax"],S)
 assert B==F(r["Bint"],h.denominator) and len(r["partition_trace"])==len(r["cross_trace"])==M+1
 assert 3*F(3*M+1,2)*eps<1 and r["Babs"]*4*S<2**63 and 8*S<2**63
 Z=[];Q=[];EZ=[];EQ=[]
 for k,(a,b)in enumerate(zip(r["partition_trace"],r["cross_trace"])):
  f=F(1,factorial(k));g=F(14*k,B)
  Z.append(F(a,4096*S)*f);Q.append(F(b,4096*S)*f*g);EZ.append(k*eps*f);EQ.append(F(3*k+1,2)*eps*f*g if k else F(0))
 def tail(t):
  x=B/t;c=3**ceil(x)
  return F(c,factorial(M+1))*x**(M+1),F(14*c,B*factorial(M))*x**(M+1)
 def point(t):
  x=B/t;Rz,Rq=tail(t)
  z=val(Z,x);q=val(Q,x);ez=val(EZ,x)+Rz;eq=val(EQ,x)+Rq
  if z<=ez:return None
  p=[F(i,j)for i in (q-eq,q+eq)for j in (z-ez,z+ez)]
  return min(p),max(p)
 rz,rq=tail(F(r["Tmin"]));assert rz==F(r["Rz"])and rq==F(r["Rq"])
 for v in r["points"]:
  t=F(v["T"]);assert point(t)==tuple(map(F,v["q"]));countp+=1
 for c in r["covers"]:
  t=F(c["Tmin"]);u=F(c["qU"]);H=[u*(a-e)-b-f for a,b,e,f in zip(Z,Q,EZ,EQ)]
  H[0]-=u*rz+rq
  assert lower_bern(H,B/t,1<<100)==F(c["min_bernstein_L"])>0
  assert lower_bern(H,B/t,1<<103)>0
  countc+=1
 for e in targets[r["h"]]:
  t=F(e["T"]);p=point(t)
  if e.get("status")=="precision nonwin":assert p is None;precision+=1;continue
  assert p==tuple(map(F,e["q"]));expoint+=1
  z,q=tail(t);assert z==F(e["Rz"])and q==F(e["Rq"])
  u=F(e["c"])
  if "cover"in e:
   assert p[1]<u<1 and e["tail_kind"]=="variable x^(M+1)"
   x=B/t;c=3**ceil(x)
   H=[u*(a-b)-d-f for a,b,d,f in zip(Z,EZ,Q,EQ)]
   H.append(-u*F(c,factorial(M+1))-F(14*c,B*factorial(M)))
   assert lower_bern(H,x,1<<100)==F(e["cover"])>0
   assert lower_bern(H,x,1<<103)>0
   excover+=1
  else:assert p[1]>=u;fail+=1
 # Alternate trace enclosure mapped back to author center by interval overlap: factor five radius (eps0+2eps_alt).
 candidate={F(3):(F("1.83"),F(".999")),F("3.5"):(F(".375"),F(".999")),F(4):(F(".23"),F(".999"))}.get(h)
 if candidate:
  t,u=candidate;x=B/t;c=3**ceil(x)
  HH=[u*(a-5*b)-d-5*f for a,b,d,f in zip(Z,EZ,Q,EQ)];HH.append(-u*F(c,factorial(M+1))-F(14*c,B*factorial(M)))
  assert lower_bern(HH,x,1<<103)>0
  print(h,"factor-five independent trace mapped radius continuous target PASS",flush=True)
 print(h,"exact initial and variable remainder Bernstein/point rows PASS",flush=True)
assert (countp,countc,expoint,excover,precision,fail)==(30,26,12,8,3,4)
print("all",countp,"initial points",countc,"covers",expoint,"extension points",excover,"extension covers",precision,"precision nonwins",fail,"failed exact points PASS")
