import json
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from pathlib import Path
import os,hashlib
os.chdir('qmbl_triangular_seam_response');r=json.load(open('transfer_rows.json'));N=1200;a,b,c,d=20,20,-20,40
def key(x,y):return ((d*x-c*y)%N,(-b*x+a*y)%N)
pts={key(x,y)for x,y in product(range(20),range(60))};assert len(pts)==N
def tr(p,dx,dy):
 t=key(dx,dy);return ((p[0]+t[0])%N,(p[1]+t[1])%N)
E={frozenset([p,tr(p,x,y)])for p in pts for x,y in [(1,0),(0,1),(-1,1)]}
assert len(E)==3*N and all(len(e)==2 for e in E)
tri={frozenset([p,tr(p,1,0),tr(p,0,1)])for p in pts}|{frozenset([tr(p,1,0),tr(p,0,1),tr(p,1,1)])for p in pts}
assert len(tri)==2*N and Counter(q for t in tri for q in t)==Counter({p:6 for p in pts})
assert Counter(frozenset(e)for t in tri for e in combinations(t,2))==Counter({e:2 for e in E})
assert all(key(x,y)!=(0,0)for x,y in product(range(-6,7),repeat=2)if 0<max(abs(x),abs(y),abs(x+y))<=6)
covered=set();intr=0;counts=Counter()
for x,W,L in [(0,8,10),(8,8,10),(16,4,20)]:
 for y in range(0,60,L):
  tile={key(X,Y)for X,Y in product(range(x,x+W),range(y,y+L))}
  assert len(tile)==80 and not(covered&tile);covered|=tile
  ints={e for e in E if e<=tile};assert len(ints)==3*W*L-2*W-2*L+1
  intr+=len(ints);counts[W,L]+=1
assert covered==pts and counts=={(8,10):12,(4,20):3} and r['internal']==intr and r['cross']==3*N-intr
U=(12*F(r['block80_site'])+3*F(r['chain80_site']))/15;alpha6=F(-3981,8000);alpha5=F(-481,1000);L0=F(-2842203,5000000)
assert U==F(r['U']) and alpha6-U==F(r['gap'])>0 and 4*N*U==F(r['raw_upper'])
assert U+F(7,10)*F(r['thermal6_sufficient'])<alpha6 and U+F(7,10)*F(r['thermal5_sufficient'])<alpha5
assert F(r['conditional_nonclass_weight'])==(alpha6-U)/(alpha6-L0)
assert F(r['TDL_block80_gap'])==alpha6-F(r['block80_site'])>0
print('modular quotient 1200 exact',dict(counts),'internal/cross',intr,3*N-intr,'gap',float(alpha6-U),'thermal',r['thermal6_sufficient'],r['thermal5_sufficient'],'weight',r['conditional_nonclass_weight'])
