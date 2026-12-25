import json,re,math
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations,product
from collections import Counter
from geometry import graph
for path in sorted(Path('official').glob('*.json')):
 d=json.loads(path.read_text(),parse_float=F);N,E,H,P,C,g=graph(d)
 kind=g['kind']
 if kind=='honeycomb':
  # Independent actual drawn rows, horizontal lengths 2,3,3,4,4,3,3,2.
  rows={-5:(-1,1),-4:(-2,0,2),-2:(-2,0,2),-1:(-3,-1,1,3),1:(-3,-1,1,3),2:(-2,0,2),4:(-2,0,2),5:(-1,1)}
  X=sorted((x,y)for x,r in rows.items()for y in r)
  E2={(i,j)for i,j in combinations(range(N),2)if (X[i][0]-X[j][0])**2+3*(X[i][1]-X[j][1])**2==4}
  H2={e:10 for e in E2}
 elif kind=='tilted':
  a,b=g['a'],g['b']
  X=sorted({((a*x+b*y)%N,(-b*x+a*y)%N)for x,y in product(range(N),repeat=2)})
  A={v:i for i,v in enumerate(X)}
  def shell(offsets):
   return {tuple(sorted((i,A[((u+a*dx+b*dy)%N,(v-b*dx+a*dy)%N)])))for i,(u,v)in enumerate(X)for dx,dy in offsets}
  E2=shell([(1,0),(-1,0),(0,1),(0,-1)]);H2={e:10 for e in E2}
  if 't2'in d['params']:
   S=shell(list(product((-1,1),repeat=2)));assert len(S)==2*N and not S&E2
   H2.update({e:int(10*abs(d['params']['t2']))for e in S})
  if 't3'in d['params']:
   S=shell([(2,0),(-2,0),(0,2),(0,-2)]);assert len(S)==2*N and not S&H2.keys()
   H2.update({e:int(10*abs(d['params']['t3']))for e in S})
 else:
  L,M=g['L'],g['M'];X=list(product(range(L),range(M)))
  def dist(x,y,n,p):return min(abs(x-y),n-abs(x-y))if p else abs(x-y)
  E2={(i,j)for i,j in combinations(range(N),2)if dist(X[i][0],X[j][0],L,g['px'])+dist(X[i][1],X[j][1],M,g['py'])==1}
  H2={e:10 for e in E2}
 assert E2==E and H2==H
 print(d['instance_id'],len(E2),dict(Counter(H2.values())),flush=True)
print("all33 independent literal graph edge sets PASS")
