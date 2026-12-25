from fractions import Fraction as R
from itertools import combinations
import json,sys
# Actual face coordinates: x=1..4,y=0..3 in source enumeration.
xy=[(x,y)for x in range(1,5)for y in range(4)]
# Independent adjacency from shared honeycomb edge geometry, triangular dual NN.
D={(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)}
adj=[[j for j,(u,v)in enumerate(xy)if(u-x,v-y)in D]for x,y in xy]
assert sum(map(len,adj))==66
inner=[i for i,a in enumerate(adj)if len(a)==6];outer=[i for i,a in enumerate(adj)if len(a)<6];assert inner==[5,6,9,10]
pairs=list(combinations(range(16),2))
def floor(q,n=10**14):r=R(q)*n;return R(r.numerator//r.denominator,n)
def ceil(q,n=10**14):return -floor(-q,n)
def enc(a,b):return [str(floor(a)),str(ceil(b))]
def ave(P):return tuple(sum(x[k]for x in P)/len(P)for k in [0,1])
def check(v):
 L=list(map(int,v['mass_low']));U=list(map(int,v['mass_high']))
 assert len(L)==len(U)==137 and L[0]>0 and all(0<=l<=u for l,u in zip(L,U))
 P=[(R(l,U[0]),R(u,L[0]))for l,u in zip(L[1:],U[1:])]
 C=[]
 for i,(a,b) in enumerate(P[:16]):assert list(map(R,v['marginals'][i]))==list(map(R,enc(a,b)))
 for k,(i,j)in enumerate(pairs):
  a,b=P[k+16];a0,b0=P[i];a1,b1=P[j]
  c,d=a-b0*b1,b-a0*a1
  x=v['pairs'][k];assert (i,j,j in adj[i])==(x['i'],x['j'],x['adjacent'])
  assert list(map(R,x['p']))==list(map(R,enc(a,b))) and list(map(R,x['cov']))==list(map(R,enc(c,d)))
  C.append((c,d))
 # Distance-shell exact averages
 dd=[]
 for i in range(16):
  d=[100]*16;d[i]=0;q=[i]
  for j in q:
   for k in adj[j]:
    if d[k]>d[j]+1:d[k]=d[j]+1;q.append(k)
  dd.append(d)
 shell=[]
 for d in range(1,7):
  vals=[C[k]for k,(i,j)in enumerate(pairs)if dd[i][j]==d]
  shell.append([d,len(vals),enc(*ave(vals)),sum(a>0 for a,b in vals),sum(b<0 for a,b in vals)])
 B=ave([P[i]for i in outer]);I=ave([P[i]for i in inner]);boundary_larger=B[0]>I[1]
 E=[C[k]for k,(i,j)in enumerate(pairs)if j in adj[i]];N=[C[k]for k,(i,j)in enumerate(pairs)if j not in adj[i]]
 T=tuple(2*sum(x[a]for x in C)for a in [0,1]);
 A=ave(E);J=ave(N);
 return dict(boundary_larger=boundary_larger,T=v['T'],mean=enc(*ave(P[:16])),boundary=enc(*B),interior=enc(*I),boundary_ratio=enc(B[0]/I[1],B[1]/I[0]),adjacent=enc(*A),nonadjacent=enc(*J),var_excess=enc(*T),positive=sum(a>0 for a,b in C),negative=sum(b<0 for a,b in C),shell=shell)
if __name__=='__main__':
 rows=json.load(sys.stdin)
 summaries=[check(v)for v in rows]
 def sign(p):
  a,b=map(R,p['cov']);return 1 if a>0 else -1 if b<0 else 0
 v=next(x for x in rows if x['T']=='1/50');w=next(x for x in rows if x['T']=='1/20')
 changes=[dict(i=p['i'],j=p['j'],adjacent=p['adjacent'],sign_low=sign(p),sign_high=sign(q))for p,q in zip(v['pairs'],w['pairs']) if sign(p)*sign(q)==-1]
 assert sum(x['adjacent'] for x in changes)==9 and sum(not x['adjacent'] for x in changes)==4
 print(json.dumps(dict(summaries=summaries,crossings=changes)))
