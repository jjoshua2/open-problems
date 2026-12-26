
from itertools import combinations,product
from collections import defaultdict,Counter
from fractions import Fraction as F
# independent literal all unordered finite vertex pairs, primitive torus.
pts=list(product(range(12),repeat=2));N=len(pts);E=[]
directions={(1,0),(0,1),(1,-1),(-1,0),(0,-1),(-1,1)}
for a,b in combinations(range(N),2):
 x,y=pts[a];u,v=pts[b]
 if ((x-u)%12,(y-v)%12)in{(i%12,j%12)for i,j in directions}:E.append((a,b))
assert len(E)==432 and set(Counter(i for e in E for i in e).values())=={6}
idx={p:i for i,p in enumerate(pts)}
rot=lambda p:((-p[1])%12,(p[0]+p[1])%12)
reflect=lambda p:(p[1],p[0])
for f in (rot,reflect):
 assert {tuple(sorted((idx[f(pts[a])],idx[f(pts[b])])) )for a,b in E}==set(E)
matching={tuple(sorted((idx[x,y],idx[x+1,y])))for x in range(0,12,2)for y in range(12)}
assert matching<=set(E) and len(matching)==72 and len({a for e in matching for a in e})==144
def mul(a,b):
 x,z=a;u,v=b;w,t=x^u,z^v;phase=((x&z).bit_count()+(u&v).bit_count()-(w&t).bit_count()+2*(z&u).bit_count())%4
 return (w,t),phase
def comm(a,b):
 if ((a[0]&b[1]).bit_count()+(a[1]&b[0]).bit_count())%2==0:return None
 p,d=mul(a,b);assert d in (1,3);return p,(2 if d==1 else -2)
def word(e,i,j):
 a,b=e;X=(1<<a if i in (1,2)else 0)|(1<<b if j in (1,2)else 0);Z=(1<<a if i in (2,3)else 0)|(1<<b if j in (2,3)else 0);return X,Z
def actual(mode):
 C=[(2,-1,-1)[(x-y)%3]if mode=='K'else 2*(-1)**x for x,y in pts]
 R=[(0,1,-1)[(x-y)%3]if mode=='K'else 0 for x,y in pts]
 # Verify mean zero, and exact squared trig-difference sums 4D along all directions.
 assert sum(C)==sum(R)==0
 Df={e:(C[e[0]]-C[e[1]],R[e[0]]-R[e[1]])for e in E}
 active=[e for e in E if any(Df[e])];Dsum=sum(a*a+3*b*b for a,b in Df.values())
 assert Dsum==N*(36 if mode=='K'else 32) # 4*2*g
 H=[word(e,i,i)for e in E for i in (1,2,3)]
 out=defaultdict(int)
 # Aggregate each real component H,current comm separately, prepare sum with sqrt3² coefficient.
 for k,factor in [(0,1),(1,3)]:
  V=[(word(e,i,j),sg*Df[e][k])for e in E for i,j,sg in [(2,1,1),(1,2,-1)]if Df[e][k]]
  inner=defaultdict(int)
  for a in H:
   for b,z in V:
    q=comm(a,b)
    if q:inner[q[0]]+=q[1]*z
  inner={s:v for s,v in inner.items()if v}
  for a,z in V:
   for b,w in inner.items():
    q=comm(a,b)
    if q:out[q[0]]-=factor*q[1]*z*w
 vals=Counter(v for v in out.values()if v)
 inc={i:[e for e in E if i in e]for i in range(N)};ac={i:[e for e in active if i in e]for i in range(N)}
 triples=0;na=F(0)
 for g in active:
  for b in set(inc[g[0]]+inc[g[1]]):
   for e in set(v for u in (set(g)|set(b))for v in ac[u]):
    triples+=1;a,b0=Df[e];c,d=Df[g];na+=F(48*abs(a*c+3*b0*d),256*N)
 return dict(mode=mode,N=N,active_edges=len(active),all_edges=len(E),triples=triples,coeff_groups=[list(v)for v in sorted(vals.items())],words=sum(vals.values()),M3_U=str(F(sum(abs(a)*v for a,v in vals.items()),256*N)),naive_U=str(na))
import json
M={k:actual(k)for k in ('K','M')}
assert M==json.loads("{\"K\":{\"mode\":\"K\",\"N\":144,\"active_edges\":432,\"all_edges\":432,\"triples\":72144,\"coeff_groups\":[[-1680,864],[-576,432],[-480,864],[-288,576],[-192,9504],[-144,6912],[-120,3456],[-96,11232],[-72,6912],[-48,18144],[24,12096],[48,12096],[96,864],[192,432],[384,432]],\"words\":84816,\"M3_U\":\"1989/8\",\"naive_U\":\"3105/4\"},\"M\":{\"mode\":\"M\",\"N\":144,\"active_edges\":288,\"all_edges\":432,\"triples\":31392,\"coeff_groups\":[[-1792,576],[-768,288],[-512,576],[-384,1152],[-256,6048],[-128,15552],[-64,6912],[64,11520],[128,3456],[256,1152],[512,144]],\"words\":47376,\"M3_U\":\"204\",\"naive_U\":\"654\"}}")
print('alternate literal triangular144, matching, binary separate cos/sin Pauli all PASS',[(k,v['words'],v['M3_U'])for k,v in M.items()])
