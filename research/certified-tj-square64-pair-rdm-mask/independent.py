from pathlib import Path
import json
I=json.loads(Path("independent_inputs.json").read_text());globals().update(I)

from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
import json
# literal tuple occupation in site-major order; hop sign from intervening occupied modes
sitecoords=[(i%4,i//4)for i in range(8)]
ed=[(i,j)for i,j in combinations(range(8),2)if sum(abs(a-b)for a,b in zip(sitecoords[i],sitecoords[j]))==1]
assert len(ed)==10
def tile(row,h):
 n=(8-h)//2;v={}
 for up in combinations(range(8),n):
  for dn in combinations(sorted(set(range(8))-set(up)),n):
   S=tuple(sorted([2*i for i in up]+[2*i+1 for i in dn]));v[S]=row["q"][len(v)]
 assert len(v)==len(row["q"]);norm=sum(a*a for a in v.values());T=0;E=0
 occ=[0]*8;spin=[0]*8
 for S,a in v.items():
  D={x//2:x%2 for x in S};assert len(D)==8-h
  u=tuple(sorted(x^1 for x in S));assert v[u]==row["spinflip"]*a
  for i,s in D.items():occ[i]+=a*a;spin[i]+=a*a*(1-2*s)
  for i,j in ed:
   if (i in D)!=(j in D):
    p,q=(i,j)if i in D else(j,i)
    src=2*p+D[p];dst=2*q+D[p]
    sg=(-1)**sum(min(src,dst)<x<max(src,dst)for x in S)
    S1=tuple(sorted((set(S)-{src})|{dst}));T-=sg*a*v[S1]
   if i in D and j in D and D[i]!=D[j]:
    # physical spin exchange is even and swaps labels with coefficient +J/2.
    S1=tuple(sorted((set(S)-{2*i+D[i],2*j+D[j]})|{2*i+D[j],2*j+D[i]}))
    E+=a*v[S1]-a*a
 assert not any(spin)
 return F(T,norm),F(E,2*norm),[F(x,norm)for x in occ]
# explicit seam and layouts alternative using all unordered physical site pairs and minimal periodic distances
sites=list(product(range(8),repeat=2));edge=[(a,b)for a,b in combinations(sites,2)if sum(min(abs(x-y),8-abs(x-y))for x,y in zip(a,b))==1]
assert len(edge)==128
owner=lambda p: (2*(p[1]//2)+p[0]//4,(p[1]%2)*4+p[0]%4)
seam=[(owner(a),owner(b))for a,b in edge if owner(a)[0]!=owner(b)[0]];assert len(seam)==48
assert len(edge)-len(seam)==80
for R in W:
 h=R["h"];J=F(R["J"]);local={}
 for inp in (0,2):
  rr=R["tiles"][str(inp)];T,E,occ=tile(rr,inp);assert T+J*E==F(rr["energy"])and list(map(str,occ))==rr["n"]
  local[inp]=(T+J*E,occ)
 ans=[]
 for P in combinations(range(8),h//2):
  def ty(i):return 2 if i in P else 0
  val=sum(local[ty(i)][0]for i in range(8))-J/4*sum(local[ty(a)][1][i]*local[ty(b)][1][j]for (a,i),(b,j)in seam)
  ans.append((val,P))
 U,P=min(ans);assert U==F(R["U"])and list(P)==R["layout"]and len(ans)=={8:70,14:8}[h]
 A=(U+4*h+J*F(320-9*h,4))/(2-J/2);assert A==F(R["A"])
 print("literal tuple wedge all tiles, both species spin flip, all layouts",h,"E",float(U),"A",float(A))
# independent geometric isoperimetric reasoning exact minimum possible r+c for partial rows/columns
for h,aa,s0 in [(8,10,6),(14,20,8)]:
 assert min(r+c for r,c in product(range(1,9),repeat=2)if r*c>=h)==s0
 assert 4*h-2*aa==2*s0
 # full row+empty row forces vertical≥16. full row with no empty row ⇒ ≥7 partial in each axis.
 assert 16>=2*s0 and 28>=2*s0
# Jensen convex integral square minimum independent via incremental convex-cost DP on small counts and all actual ranges.
def sqmin(n,B):
 assert 0<=B<=4*n
 # take B smallest marginal costs among n copies of 1,3,5,7
 q,r=divmod(B,n);v=sum(j*n for j in [1,3,5,7][:q])+(2*q+1)*r
 return v
# dual exact optimum over one moment; evaluate supporting slopes, independent of source primal.
def dual(a,V):
 slopes={F(0)}
 for i,j in combinations(range(len(V)),2):
  x=(V[j]-V[i])/(j-i)
  if x>=0:slopes.add(x)
 out=min(max(v-l*i for i,v in enumerate(V))+l*a for l in slopes)
 return out
def limits(h,Amax,Acap,k):
 n=64-h;M=128;values=[[]for _ in range(7)]
 for A in range(Amax+1):
  B=4*h-2*A;Bh=2*A;po=sqmin(n,B);ph=sqmin(h,Bh)
  # individual expansions in exact count moments; literal algebra.
  fo=5*n+9*B-2*po;ho=8*Bh-2*ph
  off=10*B-2*po+ho;total=fo+ho
  creat=A*(M-4*h+9+A)-ph
  ann=(A+1)*5*n+(9-A)*B-2*po
  aoff=A*5*n+(10-A)*B-2*po
  # independent creation map identity: R=A(M-4(h-2)+A+1)-∑_hole b²
  assert creat==A*(M-4*(h-2)+A+1)-ph
  vals=[A+F(k,M)*(F(total,4)-A),A+F(k,M)*(F(off,4)-A), (F(creat,M)if k==1 else F(A))+F(k,M)*(F(total,4)-A),(F(creat,M)if k==1 else F(A))+F(k,M)*(F(off,4)-A),F(k*ann,4*M),F(k*aoff,4*M),F(5*n-B,4)]
  # ensure separate scalar caps (not pointwise min)
  for l,v in zip(values,vals):l.append(F(v))
 d=list(dual(Acap,v)for v in values)
 return min(d[0],d[2],d[4],d[6]),min(d[1],d[3],d[5])
for R in ROWS["rows"]:
 h=R["h"];Amax=R["geom_A"];assert R["strict_A"]==(F(R["energy_A"])<Amax)
 for key in ("all_state","ground"):
  a=F(Amax)if key=="all_state"else min(F(Amax),F(R["energy_A"]));assert F(R[key]["A"])==a
  K={k:limits(h,Amax,a,k)for k in(1,2,4,8,16)}
  assert {str(k):list(map(str,v))for k,v in K.items()}==R[key]["K"]
  for r in(1,2,4,8):
   for i,nm in[(0,""),(1,"off")]:
    assert F(R[key]["orbit"][str(r)][nm+"single"])==min(K[1][i],K[r][i]/r)
    assert F(R[key]["orbit"][str(r)][nm+"trace"])==min(K[2][i],K[2*r][i]/r)
    assert F(R[key]["pi_"+nm+"single"])==min(K[1][i],K[2][i]/2)
 print("all integer mask envelope dual endpoints and D4 Ky Fan rows",h,"PASS")
# independent D4 character basis and exact orbital rotations/reflections.
def D4(q):return {(s*q[p]%8,t*q[1-p]%8)for s,t in product((1,-1),repeat=2)for p in (0,1)}
orbset={frozenset(D4(q))for q in sites};assert Counter(map(len,orbset))=={1:2,2:1,4:9,8:3}
assert orbset=={frozenset(tuple(x)for x in o)for o in ROWS["orbits"]}
# staggered moment vector basis normalized constant over tails with (-1)^(x+y); rotation maps x-axis to +y,
# y-axis to -x and tail shift odd. Literal unordered bond permutation at pi,pi.
pimaps={}
for x,y in sites:
 for ori,(dx,dy)in enumerate(((1,0),(0,1))):
  a=(-y%8,x%8);b=(-(y+dy)%8,(x+dx)%8)
  if ((b[0]-a[0])%8,(b[1]-a[1])%8)in ((1,0),(0,1)):tail=a
  else:tail=b
  target=1-ori;phase=(-1)**(x+y-tail[0]-tail[1])
  pimaps.setdefault(ori,set()).add((target,phase))
assert pimaps=={0:{(1,1)},1:{(0,-1)}}
print("D4 orbit census and literal staggered real representation PASS")

from random import Random
rng=Random(2026)
siteN={u:{v for a,b in edge for v in ([b]if u==a else [a]if u==b else [])}for u in sites}
assert all(len(z)==4 for z in siteN.values())
# Direct mask formulas, including all possible degree-zero guard terms and creation output.
for h in (8,14):
 masks=[set(rng.sample(sites,h))for _ in range(512)]
 masks.append({(x,y)for x in range(4)for y in range(2)}if h==8 else{(x,y)for x in range(5)for y in range(3)}-{(0,0)})
 for H in masks:
  O=set(sites)-H;n=len(O)
  b={u:len(v&H)for u,v in siteN.items()};d={u:4-b[u]for u in sites}
  hole_edges=[(u,v)for u,v in edge if u in H and v in H];A=len(hole_edges)
  Bo=sum(b[u]for u in O);Bh=sum(b[u]for u in H)
  assert Bo==4*h-2*A and Bh==2*A
  po=sqmin(n,Bo);ph=sqmin(h,Bh);P=sum(b[u]**2 for u in O);Q=sum(b[u]**2 for u in H)
  assert P>=po and Q>=ph
  F4=sum((1+2*b[u])*(d[u]+1)for u in O if d[u])+sum(2*b[u]*d[u]for u in H)
  O4=sum(2*b[u]*(d[u]+1)for u in O if d[u])+sum(2*b[u]*d[u]for u in H)
  D4=sum((A+1+2*b[u])*(d[u]+1)for u in O if d[u]);Doff=sum((A+2*b[u])*(d[u]+1)for u in O if d[u])
  R=sum(sum((x not in H or x in (u,v))and(y not in H or y in (u,v))for x,y in edge)for u,v in hole_edges)
  assert R==A*(128-4*h+9+A)-Q
  assert R<=A*(128-4*h+9+A)-ph
  assert F4<=5*n+9*Bo+8*Bh-2*po-2*ph and O4<=10*Bo+8*Bh-2*po-2*ph
  assert D4<=5*n*(A+1)+(9-A)*Bo-2*po and Doff<=5*n*A+(10-A)*Bo-2*po
 print("513 literal masks/creation identity/degree-zero Jensen guards",h,"PASS")
# Small exact Jensen exhaustive DP for every n<=56 and B<=4n, independent sorted-increment formula.
dp={0:0}
for n in range(1,57):
 q={}
 for a,x in dp.items():
  for b in range(5):q[a+b]=min(q.get(a+b,10**9),x+b*b)
 dp=q;assert all(sqmin(n,B)==v for B,v in dp.items())
print("all Jensen integer minima n<=56, all sums exact DP PASS")
