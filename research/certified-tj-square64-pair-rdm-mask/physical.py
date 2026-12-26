from fractions import Fraction as F
from itertools import combinations,product
import json
from pathlib import Path
T=json.loads(Path('tile_witness.json').read_text())
def sqmin(n,s):
 q,r=divmod(s,n);assert 0<=q<=4 and (q!=4 or r==0)
 return n*q*q+r*(2*q+1)
def caps(h,Amax,Acap,k):
 N=64;M=128;n=N-h
 V={q:{}for q in ('old','off','cre','creoff','ann','annoff','trace')}
 for A in range(Amax+1):
  Bo=4*h-2*A;Bh=2*A;po=sqmin(n,Bo);ph=sqmin(h,Bh)
  f4=5*n+9*Bo-2*po+8*Bh-2*ph;of4=10*Bo-2*po+8*Bh-2*ph
  R=A*(M-4*h+9+A)-ph
  W=5*n*(A+1)+(9-A)*Bo-2*po
  Wo=5*n*A+(10-A)*Bo-2*po
  vals=[A+F(k,M)*(F(f4,4)-A),A+F(k,M)*(F(of4,4)-A),(F(R,M)if k==1 else F(A))+F(k,M)*(F(f4,4)-A),(F(R,M)if k==1 else F(A))+F(k,M)*(F(of4,4)-A),F(k*W,4*M),F(k*Wo,4*M),F(5*n-Bo,4)]
  for key,v in zip(V,vals):V[key][A]=v
 def primal(vals):
  cand=[x for a,x in vals.items()if a<=Acap]
  for a,b in combinations(vals,2):
   if a<=Acap<=b:
    p=F(b-Acap,b-a);cand.append(p*vals[a]+(1-p)*vals[b])
  return max(cand)
 w={q:primal(v)for q,v in V.items()}
 return min(w[q]for q in ['old','cre','ann','trace']),min(w[q]for q in ['off','creoff','annoff'])

# Actual literal 8x8 graph + D4 symmetry. Integer reciprocal labels in Z8².
sites=list(product(range(8),repeat=2))
E={frozenset(((x,y),((x+dx)%8,(y+dy)%8)))for x,y in sites for dx,dy in [(1,0),(0,1)]};assert len(E)==128
rot=lambda a:((-a[1])%8,a[0])
refl=lambda a:(a[0],(-a[1])%8)
def images(a):
 q=a;out=set()
 for i in range(4):out|={q,refl(q)};q=rot(q)
 return out
remaining=set(sites);orbits=[]
while remaining:
 O=images(min(remaining));remaining-=O;orbits.append(sorted(O))
from collections import Counter
assert Counter(map(len,orbits))=={1:2,2:1,4:9,8:3}
assert sorted(o[0]for o in orbits if len(o)==1)==[(0,0),(4,4)]
for e in E:
 assert frozenset(map(rot,e))in E and frozenset(map(refl,e))in E
# transitive edges via translations and rotation from one seed
assert {frozenset(((x,y),((x+dx)%8,(y+dy)%8)))for x,y in sites for dx,dy in images((1,0))}==E
for h,H in [(8,{(x,y)for x in range(4)for y in range(2)}),(14,{(x,y)for x in range(5)for y in range(3)}-{(0,0)})]:
 assert len(H)==h and sum(e<=H for e in E)=={8:10,14:20}[h]
 assert all(r+c>=({8:6,14:8}[h])for r,c in product(range(1,9),repeat=2)if r*c>=h)
out=[]
for t in T:
 h=t["h"];Amax={8:10,14:20}[h];a=min(F(t["A"]),Amax);rs=[]
 for A in [F(Amax),a]:
  K={k:caps(h,Amax,A,k)for k in (1,2,4,8,16)}
  modes={str(r):dict(single=str(min(K[1][0],K[r][0]/r)),trace=str(min(K[2][0],K[2*r][0]/r)),offsingle=str(min(K[1][1],K[r][1]/r)),offtrace=str(min(K[2][1],K[2*r][1]/r)))for r in (1,2,4,8)}
  rs.append(dict(A=str(A),K={str(k):list(map(str,v))for k,v in K.items()},orbit=modes,pi_single=str(min(K[1][0],K[2][0]/2)),pi_offsingle=str(min(K[1][1],K[2][1]/2))))
 out.append(dict(h=h,J=t["J"],U=t["U"],energy_A=t["A"],geom_A=Amax,strict_A=a<Amax,all_state=rs[0],ground=rs[1]))
assert json.loads(json.dumps(dict(orbits=orbits,rows=out)))==json.loads(Path('physical_rows.json').read_text())
print('exact D4 geometry and integer moment envelopes PASS')
