import json,math
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
B=[(-1,-1),(-1,1),(1,1),(1,-1),(0,-2),(2,0)]
# Label sites by cell and internal index, not by mod coordinate. Test all literal torus pairs.
def edge(a,b,L):
 x,y,i=a;v,w,j=b
 dx=(4*(v-x)+B[j][0]-B[i][0])%(4*L);dy=(4*(w-y)+B[j][1]-B[i][1])%(4*L)
 dx=min(dx,4*L-dx);dy=min(dy,4*L-dy)
 return dx*dx+dy*dy==2 or (x,y)==(v,w)and i<4 and j<4 and (i-j)%2==1
U24=F(json.load(open('seam_vertical_rows.json'))[0]['site'])
U48=F(json.load(open('double_rows.json'))['site'])
rows=json.load(open('transfer_rows.json'))
for r in rows:
 L=r['L'];P=list(product(range(L),range(L),range(6)));E={frozenset([a,b])for a,b in combinations(P,2)if edge(a,b,L)}
 G={p:set()for p in P}
 for a,b in E:G[a].add(b);G[b].add(a)
 assert len(E)==2*len(P) and all(len(n)==4 for n in G.values())
 tri={frozenset([a,b,c])for a in G for b,c in combinations(G[a],2)if c in G[b]}
 assert Counter(p for t in tri for p in t)==Counter({p:2 for p in P})
 assert Counter(frozenset([a,b])for t in tri for a,b in combinations(t,2))==Counter(E)
 assert all(sum(p[2]<4 for p in t)==2 for t in tri)
 assert all(any(p[2]<4 for p in e)for e in E)
 # Direct torus connected subset counts through three; canonical graphs via degrees.
 sets={frozenset([p]) for p in P}
 for n in [2,3]:
  sets={s|{q}for s in sets for p in s for q in G[p]if q not in s}
  patterns={tuple(sorted(sum(q in G[p]for q in s)for p in s))for s in sets}
  assert patterns==({(1,1)}if n==2 else {(1,1,2),(2,2,2)})
 # verify exact cell tiling (without coordinate wrapping, each tile 1x2-cell vertical? 12 tile 2x1)
 widths={4:[2,2],6:[4,2],8:[4,4]}[L]
 tiles=[];x=0
 for width in widths:
  for y in range(0,L,2):
   Q={(a,b,i)for a in range(x,x+width)for b in range(y,y+2)for i in range(6)}
   inside={e for e in E if e<=Q}
   # tile graph expected from nonperiodic physical distances actual cells.
   def openedge(a,b):
    x,y,i=a;v,w,j=b;dx=4*(v-x)+B[j][0]-B[i][0];dy=4*(w-y)+B[j][1]-B[i][1]
    return dx*dx+dy*dy==2 or (x,y)==(v,w)and i<4 and j<4 and (i-j)%2==1
   expected={frozenset([a,b])for a,b in combinations(Q,2)if openedge(a,b)}
   assert inside==expected and len(inside)==(40 if width==2 else 84)
   tiles.append((Q,inside,width))
  x+=width
 assert sum(len(q)for q,_,_ in tiles)==len(P) and set().union(*(q for q,_,_ in tiles))==set(P)
 n=len(P);N2=sum(w==2 for _,_,w in tiles);N4=sum(w==4 for _,_,w in tiles)
 assert (N2,N4)==(r['tiles24'],r['tiles48'])
 inside=sum(len(i)for _,i,_ in tiles);assert inside==r['inside'] and len(E)-inside==r['cross']
 U=(24*N2*U24+48*N4*U48)/n;assert U==F(r['U']) and 4*n*U==F(r['raw_total'])
 for key,Lc in [('depth4',F(-383,1000)),('square_connector_product',F(-313,750))]:
  row=r['classes'][key];gap=Lc-U
  assert gap==F(row['gap'])>0 and F(row['conditional_nonclass_weight'])==gap/(Lc+F(2246893,5000000))
  T=F(math.floor(gap*F(10,7)*10**6),10**6);assert T==F(row['T_sufficient']) and U+F(7,10)*T<Lc
 print('PASS literal torus all triangles/degree, classes, tile partition and exact thresholds',L)
