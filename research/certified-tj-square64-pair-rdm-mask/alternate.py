from fractions import Fraction as F
from itertools import combinations,product
import json
from pathlib import Path
W=json.loads(Path('tile_witness.json').read_text())
def apply(b,ops):
 s=1
 for idx,make in ops:
  bit=1<<idx
  if bool(b&bit)==make:return None
  s*=(-1)**((b&(bit-1)).bit_count());b^=bit
 return b,s
for r in W:
 J=F(r['J']);h=r['h'];local={}
 for q,inp in r['tiles'].items():
  n=(8-int(q))//2;v={}
  for U in combinations(range(8),n):
   for D in combinations(sorted(set(range(8))-set(U)),n):
    b=sum(1<<i for i in U)+sum(1<<(8+i)for i in D)
    v[b]=(-1)**sum(i<j for i in D for j in U)*inp['q'][len(v)]
  norm=sum(z*z for z in v.values());e=F();occ=[F()]*8;mz=[F()]*8
  for b,z in v.items():
   u=b&255;d=b>>8
   for i in range(8):
    occ[i]+=F(z*z*((u>>i&1)+(d>>i&1)),norm);mz[i]+=F(z*z*((u>>i&1)-(d>>i&1)),2*norm)
   for y,x in product(range(2),range(4)):
    i=x+4*y
    for dx,dy in [(1,0),(0,1)]:
     if x+dx>=4 or y+dy>=2:continue
     j=x+dx+4*(y+dy)
     if ((u>>i&1)and(d>>j&1))or((d>>i&1)and(u>>j&1)):
      e-=J*F(z*z,2*norm)
      if u>>i&1:ops=[(i,0),(8+i,1),(8+j,0),(j,1)]
      else:ops=[(8+i,0),(i,1),(j,0),(8+j,1)]
      z0,sg=apply(b,ops);e+=J*F(sg*z*v[z0],2*norm)
     for a,c in [(i,j),(j,i)]:
      if (u|d)>>a&1:continue
      for s in (0,8):
       t=apply(b,[(s+c,0),(s+a,1)])
       if t:e-=F(t[1]*z*v[t[0]],norm)
  assert e==F(inp['energy']) and list(map(str,occ))==inp['n'] and not any(mz)
  local[int(q)]=(e,occ)
 # explicit literal 8x8 periodic edges, count and pair layout; local spin moments zero, fixed species hop crossing zero.
 H=sum(local[2 if a in r['layout']else 0][0]for a in range(8));E=set()
 def loc(x,y):return (2*(y//2)+x//4,4*(y%2)+x%4)
 for x,y in product(range(8),repeat=2):
  for xx,yy in [((x+1)%8,y),(x,(y+1)%8)]:
   edge=frozenset(((x,y),(xx,yy)));assert edge not in E;E.add(edge)
   a,i=loc(x,y);b,j=loc(xx,yy)
   if a!=b:H-=J/4*local[2 if a in r['layout']else 0][1][i]*local[2 if b in r['layout']else 0][1][j]
 assert len(E)==128 and H==F(r['U'])
 assert (H+4*h+J*F(320-9*h,4))/(2-J/2)==F(r['A'])
 print('independent spin-major all local CAR and 8x8 seam PASS',h,float(H))
