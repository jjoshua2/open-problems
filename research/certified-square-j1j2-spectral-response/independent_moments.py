
from itertools import combinations,product
from collections import defaultdict,Counter
from fractions import Fraction as F
from functools import lru_cache
# independent literal torus by all unordered pairs, not displacement loops.
pts=list(product(range(8),repeat=2));N=len(pts);E=[]
for i,j in combinations(range(N),2):
 x,y=pts[i];u,v=pts[j];a=min((x-u)%8,(u-x)%8);b=min((y-v)%8,(v-y)%8)
 if a+b==1:E.append((i,j,0))
 elif a==b==1:E.append((i,j,1))
assert Counter(k for _,_,k in E)=={0:128,1:128}
def mul(a,b):
 x,z=a;u,v=b;w,t=x^u,z^v
 parity=((x&z).bit_count()+(u&v).bit_count()-(w&t).bit_count()+2*(z&u).bit_count())%4
 return (w,t),parity
def comm(a,b):
 if ((a[0]&b[1]).bit_count()+(a[1]&b[0]).bit_count())%2==0:return None
 p,d=mul(a,b);assert d in (1,3);return p,(2 if d==1 else -2)
def word(e,i,j):
 a,b=e[:2];X=(1<<a if i in (1,2)else 0)|(1<<b if j in (1,2)else 0)
 Z=(1<<a if i in (2,3)else 0)|(1<<b if j in (2,3)else 0)
 return X,Z
def actual(mode):
 f=[(-1)**(x+(y if mode=='Q'else 0))for x,y in pts];C=[];H=[];active=[]
 for e in E:
  a,b,k=e
  if f[a]!=f[b]:
   C.extend([(word(e,2,1),k,f[a]),(word(e,1,2),k,-f[a])]);active.append(e)
  H.extend((word(e,i,i),k,1)for i in (1,2,3))
 # Aggregate entire inner [H,C] first (imaginary factor i), then commute outer C.
 inner=defaultdict(int)
 for a,k,w in H:
  for b,l,z in C:
   q=comm(a,b)
   if q:inner[q[0],k+l]+=q[1]*w*z
 inner={s:v for s,v in inner.items()if v};out=defaultdict(lambda:[0]*4)
 for a,k,w in C:
  for (b,l),z in inner.items():
   q=comm(a,b)
   if q:out[q[0]][k+l]-=q[1]*w*z
 groups=Counter(tuple(v)for v in out.values()if any(v))
 # Alternate local motif action (physical exchange and imaginary-current divided by i).
 @lru_cache(None)
 def local(ee):
  e,b,g=ee;n=1+max(max(p)for p in ee);d=1<<n
  def act(v,p,H):
   i,j=p;o=defaultdict(int)
   for s,w in v.items():
    a,b=1-2*(s>>i&1),1-2*(s>>j&1)
    if H:o[s]+=w*a*b
    if a!=b:o[s^(1<<i)^(1<<j)]+=w*(2 if H else a-b)
   return {s:w for s,w in o.items()if w}
  sums=[0]*d
  for z in range(d):
   M=defaultdict(int)
   for steps,c in [(((g,False),(b,True),(e,False)),-1),(((b,True),(g,False),(e,False)),1),(((e,False),(g,False),(b,True)),1),(((e,False),(b,True),(g,False)),-1)]:
    v={z:1}
    for p,H in steps:v=act(v,p,H)
    for s,w in v.items():M[s]+=c*w
   for a,w in M.items():sums[a]+=abs(w)
  return F(max(sums),16*N)
 vals=[F(0)]*4;cnt=[0]*4
 inc={i:[e for e in E if i in e[:2]]for i in range(N)}
 ac={i:[e for e in active if i in e[:2]]for i in range(N)}
 for g in active:
  for b in set(inc[g[0]]+inc[g[1]]):
   U=set(b[:2])|set(g[:2])
   for e in set(v for u in U for v in ac[u]):
    k=g[2]+b[2]+e[2];Q=sorted(U|set(e[:2]));m={v:i for i,v in enumerate(Q)}
    ee=tuple(tuple(m[i]for i in t[:2])for t in (e,b,g));vals[k]+=local(ee);cnt[k]+=1
 return dict(local_row_sum_poly=list(map(str,vals)),naive_poly=[str(F(3*n,N))for n in cnt],ordered_triples=cnt,pauli_groups=[[list(k),n]for k,n in sorted(groups.items())],pauli_strings=sum(groups.values()))

import json
M={k:actual(k)for k in ('Q','stripe')};assert M==json.loads("{\"Q\":{\"local_row_sum_poly\":[\"172\",\"232\",\"0\",\"0\"],\"naive_poly\":[\"402\",\"504\",\"0\",\"0\"],\"ordered_triples\":[8576,10752,0,0],\"pauli_groups\":[[[-112,0,0,0],256],[[-48,0,0,0],128],[[-32,0,0,0],128],[[-24,0,0,0],512],[[-16,-16,0,0],256],[[-16,0,0,0],2560],[[-8,0,0,0],5376],[[-8,4,0,0],1024],[[-8,8,0,0],512],[[0,-8,0,0],1536],[[0,-4,0,0],5120],[[0,4,0,0],3072],[[0,8,0,0],3072],[[0,16,0,0],256],[[4,0,0,0],3584],[[16,0,0,0],384],[[32,-32,0,0],128]],\"pauli_strings\":27904},\"stripe\":{\"local_row_sum_poly\":[\"42\",\"264\",\"456\",\"172\"],\"naive_poly\":[\"93\",\"600\",\"1032\",\"402\"],\"ordered_triples\":[1984,12800,22016,8576],\"pauli_groups\":[[[-48,0,-128,0],128],[[-32,96,-32,0],64],[[-16,-32,-32,0],64],[[-16,0,0,0],128],[[-16,16,-48,0],128],[[-8,0,-24,0],256],[[-8,0,0,-16],128],[[-8,0,0,0],256],[[-8,24,0,0],256],[[-4,-4,0,0],512],[[-4,0,-12,0],512],[[0,-64,0,-112],256],[[0,-24,0,0],512],[[0,-16,0,0],2176],[[0,-16,8,0],256],[[0,-8,-8,0],512],[[0,-8,0,0],4608],[[0,-8,8,0],256],[[0,-8,12,0],1024],[[0,-4,-4,0],1024],[[0,-4,0,0],2048],[[0,0,-24,0],1536],[[0,0,-16,0],5120],[[0,0,-8,0],11008],[[0,0,-4,0],3072],[[0,0,0,-32],128],[[0,0,0,-24],512],[[0,0,0,-16],2688],[[0,0,0,-8],6912],[[0,0,0,4],3584],[[0,0,0,16],384],[[0,0,0,32],64],[[0,0,4,0],7168],[[0,0,8,0],1536],[[0,0,16,0],128],[[0,4,-12,0],1536],[[0,4,0,0],2560],[[0,8,-16,0],1024],[[0,8,-12,0],1024],[[0,8,-4,0],1024],[[0,8,8,0],512],[[0,16,16,0],128],[[4,-12,0,0],512],[[4,0,0,0],256],[[8,-32,-8,0],256],[[8,-24,0,0],256],[[8,-8,16,0],512],[[16,-48,0,-48],128],[[16,-48,0,0],128],[[16,-32,0,0],128],[[16,0,0,32],64]],\"pauli_strings\":68992}}");print('all alternate literal64 binary Pauli and local moments PASS',[(k,v['pauli_strings'])for k,v in M.items()])
