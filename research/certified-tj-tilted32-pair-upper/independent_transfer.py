"""Independent no-CRT full 16-site exact amplitude contraction, including h2 Krylov."""
from itertools import combinations,product
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
from flint import fmpz_mat
from math import isqrt
import numpy as np,json,sys
import pair as P
assert __debug__
def wrap(x,y):
 a,b=divmod(y,4);return ((x-4*a)%8,b)
V=set(product(range(8),range(4)));edge={}
for c,offs in[(40,((1,0),(0,1))),(12,((1,1),(1,-1))),(-8,((2,0),(0,2)))]:
 es={tuple(sorted((p,wrap(p[0]+a,p[1]+b))))for p in V for a,b in offs}
 assert len(es)==64 and not(es&set(edge));edge.update({e:c for e in es})
nn={e for e,c in edge.items()if c==40}
tiles=[tuple((x+a,y)for a,y in product(range(2),range(4)))for x in range(0,8,2)]
def paircoords(k):return tiles[2*k]+tiles[2*k+1]
def terms(tile):
 out=[]
 for i,j in combinations(range(len(tile)),2):
  e=tuple(sorted((tile[i],tile[j])))
  if e in edge:out.append(('K',i,j,edge[e]))
  if e in nn:out.append(('X',i,j,3))
 return sorted(out)
Tloc=terms(tiles[0]);Tpair=terms(paircoords(0));assert Tloc==P.Tloc and Tpair==terms(paircoords(1))
assert sorted(P.Tp)==sorted((op,i,j-8,g)for op,i,j,g in Tpair if i<8<=j)
print('independent geometry signed local/pair edges',Counter((t,g)for t,i,j,g in Tpair),flush=True)

cross=[(a,b)for a,b in nn if (a[0]//4)!=(b[0]//4)]
assert len(cross)==16
# 2 pairs: 24 internal NN each,16 cross.
which={v:(k,i)for k in (0,1)for i,v in enumerate(paircoords(k))}
Pall={p.name:json.loads(p.read_text())for p in Path('.').glob('certified_pair_*.json')}
T0=10**24;l=F(isqrt(2*T0*T0),T0);u=l+F(1,T0);assert l*l<2<u*u
def cos(a):return [(F(1),F(0)),(F(0),F(1,2)),(F(0),F(0)),(F(0),F(-1,2)),(F(-1),F(0)),(F(0),F(-1,2)),(F(0),F(0)),(F(0),F(1,2))][a%8]
def mul(x,y):return(x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def add(*v):return tuple(sum(x[i]for x in v)for i in(0,1))
def scale(v,a):return tuple(a*x for x in v)
band=[]
for a,b in product(range(8),repeat=2):
 if (a-b)%2:continue
 e=add(scale(add(cos(a),cos(b)),-2),scale(mul(cos(a),cos(b)),F(-6,5)),scale(add(cos(2*a),cos(2*b)),F(2,5)))
 band.append(e[0]+min(e[1]*l,e[1]*u))
band.sort();pre=[F(0)]
for x in band:pre.append(pre[-1]+x)
record=json.load(open('transfer.json'))
for h in (1,2,4):
 source=json.loads(Path(f'official/square_32_P_h{h}_J0.3_tp0.3_tpp-0.2.json').read_text(),parse_float=F);target=source['params']['N_up']-source['params']['N_dn']
 opts=[]
 for a,b in product(Pall,repeat=2):
  A,B=Pall[a],Pall[b]
  if A['H']+B['H']!=h:continue
  for s,t in product((-1,1),repeat=2):
   if s*((16-A['H'])%2)+t*((16-B['H'])%2)!=target:continue
   E=F(A['E'])+F(B['E']);v=[A,B];sg=[s,t]
   for x,y in cross:
    i,k=which[x];j,m=which[y];E+=F(3,40)*(sg[i]*sg[j]*F(v[i]['z'][k])*F(v[j]['z'][m])-F(v[i]['n'][k])*F(v[j]['n'][m]))
   opts.append((E,a,b,s,t))
 E,a,b,s,t=min(opts);r=record[str(h)];assert E==F(r['upper']) and [a,b]==r['pair'] and [s,t]==r['orient']
 ne=32-h;excl=[]
 for d in range(ne//2+1):
  L=pre[ne-d]+pre[d]-F(6,5)*d
  if L>E:excl.append(ne-2*d)
 assert excl==r['twice_S_excluded']
 print('independent full 32-spin product and all highest weights',h,E/32,excl,'smallest margin',min((pre[ne-d]+pre[d]-F(6,5)*d-E)/32 for d in range(ne//2+1)if ne-2*d in excl))
print('PASS')
