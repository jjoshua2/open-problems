"""Independent exact finite geometry audit of #324850's local patch. No borrowed PSD data."""
from itertools import product
from collections import Counter,deque
from fractions import Fraction as F
from math import gcd

def edge(a,b):return tuple(sorted((a,b)))
def geom(L):
 xx=list(product(range(L),repeat=2));N=L*L
 ix={p:i for i,p in enumerate(xx)};I=lambda x,y:ix[(x%L,y%L)]
 # Official verifier convention: even-even plaquette main diagonal, odd-odd anti-diagonal.
 nn={edge(I(x,y),I(x+1,y)) for x,y in xx}|{edge(I(x,y),I(x,y+1)) for x,y in xx}
 dd={edge(I(x,y),I(x+1,y+1)) for x in range(0,L,2) for y in range(0,L,2)}|{edge(I(x+1,y),I(x,y+1)) for x in range(1,L,2) for y in range(1,L,2)}
 assert len(nn)==2*N and len(dd)==N//2 and len({i for b in dd for i in b})==N
 # Each dimer square supplies two triangles; base is the dimer, apex adjacent to both endpoints.
 triangles={(a,b,c) for a,b in dd for c in range(N) if edge(a,c) in nn and edge(b,c) in nn};assert len(triangles)==N
 assert Counter(edge(i,c) for a,b,c in triangles for i in (a,b))=={b:1 for b in nn}
 def make(fn):return tuple(I(*fn(x,y)) for x,y in xx)
 gens=[make(f) for f in (lambda x,y:(x+2,y),lambda x,y:(x,y+2),lambda x,y:(1-y,1-x),lambda x,y:(y,x),lambda x,y:(x+1,2-y))]
 for p in gens:
  assert {edge(p[a],p[b]) for a,b in nn}==nn and {edge(p[a],p[b]) for a,b in dd}==dd
 group={tuple(range(N))};q=deque(group)
 while q:
  p=q.popleft()
  for g in gens:
   z=tuple(g[i] for i in p)
   if z not in group:group.add(z);q.append(z)
 # Coordinates in #324850 README.
 def site(u,v,s):return I(u+v+s,u-v+(s+u+v)%2)
 ds={(u,v):edge(site(u,v,0),site(u,v,1)) for u,v in product(range(3),repeat=2)}
 assert len({i for b in ds.values() for i in b})==18 and set(ds.values())<=dd
 ts=[]
 for u,v in ds:
  for sign in (-1,1):
   a=(u,v+sign) if (u+v)%2==0 else (u+sign,v)
   if a in ds:
    apex=site(*a,0 if sign==1 else 1);ts.append((*ds[(u,v)],apex))
 assert len(ts)==12 and set(ts)<=triangles
 # Shift support B resides on first two rows of dimers; shifts must correspond
 # to actual global symmetries, not merely coordinate relabeling of spectators.
 B=list(product(range(3),range(2),range(2)));origin=tuple(site(*a) for a in B)
 X=lambda u,v,s:(2-u,v,s^int((u+v)%2==0))
 Y=lambda u,v,s:(u,2-v,s^int((u+v)%2==1))
 Z=lambda u,v,s:(1+v,u,s)
 for f in (X,Y,Z,lambda u,v,s:X(*Z(u,v,s))):
  target=tuple(site(*f(*a)) for a in B);assert len(set(target))==12
  assert any(tuple(g[i] for i in origin)==target for g in group)
 # Averaging every patch over global finite group gives perfectly uniform coverage.
 dc=Counter();tc=Counter()
 for p in group:
  for a,b in ds.values():dc[edge(p[a],p[b])]+=1
  for a,b,c in ts:tc[(*edge(p[a],p[b]),p[c])]+=1
 assert set(dc)==dd and set(tc)==triangles and len(set(dc.values()))==len(set(tc.values()))==1
 norm=F(len(group)*6,N//2);assert F(next(iter(tc.values())),1)==norm and F(next(iter(dc.values())),1)==norm*F(3,2)
 print('finite geometry',L,'group',len(group),'dimers',len(dd),'triangles',len(triangles),'patch dimer coverage',next(iter(dc.values())),'triangle coverage',next(iter(tc.values())),flush=True)
 return len(group)
if __name__=='__main__':
 for L in (6,8,10,12,14,16,18):geom(L)
 a=F(65227935,10**8);g=F(7,10);old=F(-408135,10**6);own=F(-1123447,1600000)
 A=656194865308189942560438741193911724846935441408;B=1461317704263484113554382132217837863403825686016;S=48236203084853806632439399189128516728530496
 print('large-torus-only residual trivial bound',F(-3*(A+S),2*B),float(F(-3*(A+S),2*B)))
 print('square needed at .7', (old+F(3,8))/(g-a),float((old+F(3,8))/(g-a)))
 for name,b in [('own rigorous finite',own),('Wang 12 numerical',F(-674200,10**6)),('Wang 16 numerical',F(-674580,10**6)),('FMP large-only conditional',F(-3*(A+S),2*B))]:
  E=-F(3,8)+(g-a)*b;print(name,float(E),float(E-old))
