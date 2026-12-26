from itertools import combinations,product
from collections import Counter,defaultdict
from fractions import Fraction as F
from pathlib import Path
import json
I=json.loads(Path('inputs.json').read_text())
expected=json.loads(Path('rows.json').read_text())
N=64;sites=list(product(range(8),repeat=2))
# Independent literal unordered point pairs with cyclic nearest distances.
e=[]
for i,j in combinations(range(N),2):
 x,y=sites[i];a,b=sites[j];u=min(abs(x-a),8-abs(x-a));v=min(abs(y-b),8-abs(y-b))
 if (u,v)in ((1,0),(0,1)):e.append((i,j,0))
 elif (u,v)==(1,1):e.append((i,j,1))
assert Counter(t for i,j,t in e)=={0:128,1:128}
def bit(xs):return sum(1<<i for i in xs)
C=[bit(i for i,(x,y)in enumerate(sites)if f(x,y))for f in (lambda x,y:(x+y)%2,lambda x,y:x%2,lambda x,y:y%2)]
full=(1<<N)-1;allC=C+[full^z for z in C]
assert min((a^b).bit_count()for a,b in combinations(allC,2))==32
# Validate translation x/y and swap-axis symmetry and reversal at literal graph level.
ix={s:i for i,s in enumerate(sites)}
edge_set={(i,j,t)for i,j,t in e}
for f in (lambda x,y:((x+1)%8,y),lambda x,y:(x,(y+1)%8),lambda x,y:(y,x)):
 p=[ix[f(x,y)]for x,y in sites]
 assert {(*sorted((p[i],p[j])),t)for i,j,t in e}==edge_set
assert all((a^b).bit_count()>8 for a,b in combinations(allC,2))
# Direct matrix 4 S_i·S_j = 2 SWAP −I, equivalent Pauli via exact 2x2 matrix multiplication.
X=[[0,1],[1,0]];Y=[[0,-1j],[1j,0]];Z=[[1,0],[0,-1]]
for a,b,c,d in product(range(2),repeat=4):
 z=sum(A[a][c]*A[b][d]for A in (X,Y,Z))
 assert z==2*int(a==d and b==c)-int(a==c and b==d)
def graph(center,r):
 P={center^bit(xs):j for j in range(r+1)for xs in combinations(range(N),j)}
 assert len(P)==[1,65,2081][r]
 # Build actual state adjacency maps, count exact internal sig and outside graph.
 D={};Q=defaultdict(Counter);out={}
 for s,k in P.items():
  d=[0,0];i0=[[0,0]for _ in range(3)];o={}
  for i,j,t in e:
   opp=((s>>i)^(s>>j))&1
   d[t]+=1-2*opp
   if opp:
    y=s^(1<<i)^(1<<j)
    if y in P:i0[P[y]][t]+=1
    else:assert y not in o;o[y]=t;Q[y][t]+=1
  D[s]=(k,*d,*[z for a in i0 for z in a]);out[s]=o
 # For each external y, direct M^TM polynomial row coefficients; integer edge-product counts.
 B=set()
 for s,o in out.items():
  b=[0,0,0]
  for y,t in o.items():
   for l in (0,1):b[t+l]+=Q[y][l]
  B.add(tuple(b))
 assert all((y^center).bit_count()<=r+2 for y in Q)
 return len(P),len(Q),set(D.values()),B
def calc(g,J,r):
 P,Q,S,B=g;L=None;bw=None
 for w in ([20]if r<2 else range(1,41)):
  W=[20,20,w];x=[]
  for k,d0,d1,*a in S:
   inter=sum((a[2*j]+J*a[2*j+1])*W[j]for j in range(3))
   x.append((d0+J*d1-2*inter/W[k])/4)
  v=min(x)
  if L is None or v>L:L,bw=v,w
 b=max(F(n0+n1*J+n2*J*J,4)for n0,n1,n2 in B)
 return L,b,bw,P,Q
G={}
for m,c in zip(('neel','stripe'),C):
 for r in (0,1,2):G[m,r]=graph(c,r)
def cap(L,B,U):
 g=L-U
 return (B/(B+g*g),True,g)if g>0 else (F(1),False,g)
count=0;strict=0;vs=0
for a in I['anchors']:
 J=F(a['J']);U=64*F(a['U'])
 previous=I['prior'][str(float(J)).rstrip('0').rstrip('.')if J==1 else str(float(J))]
 for r in (0,1,2):
  pc=[]
  for m in ('neel','stripe'):
   L,B,w,P,Q=calc(G[m,r],J,r);p,yes,gap=cap(L,B,U);pc.append(p)
   row=expected[count];count+=1
   assert (row['J'],row['r'],row['mode'])==(a['J'],r,m)
   assert (F(row['U']),F(row['L']),F(row['B']),row['w'],row['P'],row['Q'],F(row['gap']),F(row['cap']),row['strict'])==(U,L,B,w,P,Q,gap,p,yes)
   old=min(F(1),F(previous[m])/F((64-2*r)**2,4*64**2))
   assert old==F(row['prior_markov']) and row['strict_vs_prior']==(p<old)
   assert int(row['outward'])==-((-p.numerator*10**9)//p.denominator);strict+=yes;vs+=p<old
  row=expected[count];count+=1;p=max(pc)
  old=min(F(1),(F(previous['neel'])+F(previous['stripe']))/F((64-2*r)**2,4*64**2))
  assert row['mode']=='union' and row['J']==a['J'] and row['r']==r and F(row['cap'])==p and F(row['prior_markov'])==old and row['strict']==(p<1)and row['strict_vs_prior']==(p<old)
  assert int(row['outward'])==-((-p.numerator*10**9)//p.denominator);strict+=p<1;vs+=p<old
 print('J',a['J'],'nine exact rows PASS',flush=True)
assert count==135 and strict==vs==129
print('all 135 exact rows; 129 strict vs both baseline and macro, 6 nonwins')
