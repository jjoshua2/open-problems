import json,sys
from itertools import combinations,product
from collections import defaultdict
from fractions import Fraction as F
data=json.load(sys.stdin);CI,P=data[:2]
N=36;ks=list(product(range(6),repeat=2));ix={k:i for i,k in enumerate(ks)};w=[2,1,-1,-2,-1,1]
eps=[-w[x]-w[y]for x,y in ks]
assert sum(sorted(eps)[:13])==-28
def sm(i,j):return tuple((a+b)%6 for a,b in zip(ks[i],ks[j]))
def wdiff(i,j):return sum(w[(a-b)%6]for a,b in zip(ks[i],ks[j]))
groups=defaultdict(list)
for i,j in combinations(range(36),2):groups[sm(i,j)].append((i,j))
def action(s,i,cre):
 if bool(s>>i&1)==cre:return None
 return (s^(1<<i),(-1)**(s%(1<<i)).bit_count())
trans={}
for i,j in combinations(range(36),2):
 trans[i,j]=[(a,b,wdiff(a,i)-wdiff(b,i))for a,b in groups[sm(i,j)] if wdiff(a,i)!=wdiff(b,i)]
for row in CI:
 B,v=row['basis'],row['q'];mp=dict(zip(B,v));assert len(mp)==len(B)==len(v) and all(0<=s<2**36 and s.bit_count()==13 for s in B)
 norm=sum(c*c for c in v);K=sum(c*c*sum(eps[i]for i in range(N)if s>>i&1)for s,c in mp.items())*36;D=0
 for s,c in mp.items():
  if c==0:continue
  for i,j in combinations([i for i in range(36)if s>>i&1],2):
   t,sg=action(s,i,False);t,x=action(t,j,False);sg*=x
   for a,b,w0 in trans[i,j]:
    q=action(t,b,True)
    if not q:continue
    u,x=q;q=action(u,a,True)
    if not q:continue
    u,y=q
    if u in mp:D+=c*mp[u]*sg*x*y*w0
 assert [norm,K,D]==list(map(int,[row['norm'],row['Kscaled'],row['Iscaled']]))
 assert F(K+F(row['V'])*D,36*36*norm)==F(row['U'])
 print("alternate antisymmetrized pair matrix PASS",row['V'],len(B))
# independent V10 tile: geometry by Manhattan toroidal distance; hopping via unordered orientation and doubled real product.
edges=[(i,j)for i,j in combinations(range(36),2)if sum(min(abs(a-b),6-abs(a-b))for a,b in zip((i%6,i//6),(j%6,j//6)))==1]
assert len(edges)==72
owner={};rho={};K=D=F(0);inn=0
for t,T in enumerate(P['tiles']):
 v=T['q'];n=T['n'];S=[sum(1<<i for i in c)for c in combinations(range(9),n)];mp=dict(zip(S,v));norm=sum(c*c for c in v)
 assert norm==int(T['norm']) and len(set(T['tile']))==9
 for j,i in enumerate(T['tile']):
  assert i not in owner;owner[i]=t
  rho[i]=F(sum(c*c for s,c in mp.items()if s>>j&1),norm)
  assert rho[i]==F(T['density'][j])
 E=[(T['tile'].index(i),T['tile'].index(j))for i,j in edges if i in T['tile'] and j in T['tile']];assert len(E)==12;inn+=len(E)
 k=d=0
 for i,j in E:
  for s,c in mp.items():
   d+=c*c*(s>>i&1)*(s>>j&1)
   a=action(s,j,False)
   if a:
    b=action(a[0],i,True)
    if b:k-=2*c*mp[b[0]]*a[1]*b[1]
 assert F(k,norm)==F(T['K']) and F(d,norm)==F(T['D'])
 K+=F(k,norm);D+=F(d,norm)
assert inn==48 and len(owner)==36 and sum(T['n']for T in P['tiles'])==13
D+=sum(rho[i]*rho[j]for i,j in edges if owner[i]!=owner[j])
assert K/36==F(P['K']) and D/36==F(P['C']) and (K+10*D)/36==F(P['U'])
print("alternate tile all72 bonds PASS")
# literal four matchings of 6×6 periodic graph
sets=[]
for dim,off in product([0,1],[0,1]):
 E=set()
 for x,y in product(range(6),repeat=2):
  a=(x,y);b=((x+1)%6,y) if dim==0 else (x,(y+1)%6)
  if a[dim]%2==off:E.add(tuple(sorted((a[0]+6*a[1],b[0]+6*b[1]))))
 assert len(E)==18 and len({i for e in E for i in e})==36
 sets.append(E)
assert set.union(*sets)==set(edges) and sum(map(len,sets))==len(edges)
print("literal exact four disjoint perfect matchings PASS")
