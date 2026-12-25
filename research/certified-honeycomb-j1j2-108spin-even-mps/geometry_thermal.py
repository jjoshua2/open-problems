from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import json,hashlib
p=Path('qmbl_honeycomb_j1j2_mps_frozen')
w=json.loads((p/'selected_integer.json').read_text());g=w['graph'];nx,ny=g['shape'];assert (nx,ny)==(3,2)
R=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)];C=[(0,0),(1,1),(2,-1)]
sites=sorted((x+i,y+j,s)for x,y,s in R for i,j in C);assert len(sites)==len(set(sites))==18
coords=list(map(tuple,g['coords']));assert set(coords)==set(product(range(3),range(2)))
L,M=18,12
owners={}
for u,v in product(range(2),repeat=2):
 for k,(x,y)in enumerate(coords):
  for i,(a,b,s)in enumerate(sites):
   q=((3*x+a+9*u)%L,(3*y+b+6*v)%M,s);assert q not in owners;owners[q]=(u,v,k,i)
assert len(owners)==2*L*M
# Dual triangle adjacency, independent geometric construction
def corners(q):
 x,y,s=q
 if s==0:return frozenset(((x,y),((x+1)%L,y),(x,(y+1)%M)))
 return frozenset((((x+1)%L,(y+1)%M),((x+1)%L,y),(x,(y+1)%M)))
D={};adj={p:set()for p in owners}
for v in owners:
 for e in combinations(corners(v),2):D.setdefault(frozenset(e),[]).append(v)
for a,b in D.values():adj[a].add(b);adj[b].add(a)
assert all(len(s)==3 for s in adj.values())
NN={frozenset((a,b))for a in owners for b in adj[a]}
NNN={frozenset((a,b))for a in owners for c in adj[a]for b in adj[c]if a!=b}
assert len(NN)*2==3*len(owners) and len(NNN)==3*len(owners)
inside=Counter();outside=Counter();links=[]
for t,es in ((1,NN),(2,NNN)):
 for a,b in es:
  u,v,k,i=owners[a];u2,v2,k2,i2=owners[b];A=(u,v);B=(u2,v2)
  if A==B==(0,0):
   inside[t]+=1
   if k!=k2:links.append((k,k2,i,i2,t)if k<k2 else(k2,k,i2,i,t))
  elif A==(0,0)or B==(0,0):outside[t]+=1
assert inside=={1:144,2:252} and outside=={1:36,2:144}
assert sorted(links)==sorted(map(tuple,g['links']))
print('independent dual honeycomb torus tiling',len(owners),'internal',inside,'allocated crossing',dict((k,v//2)for k,v in outside.items()))
r=json.loads(Path('qmbl_honeycomb_j1j2_mps_receipt/result.json').read_text());t=json.loads(Path('qmbl_honeycomb_j1j2_mps_receipt/transfer.json').read_text())
n=int(r['norm_self'])+int(r['norm_cross']);h=int(r['H_self'])+int(r['H_cross']);U=F(r['physical_upper']);old=F(t['old_upper']);L=F(t['class_floor']);Lglob=F('-.4523')
assert n>0 and 0<=U-F(h,40*108*n)<F(1,10**9)
assert old-U==F(t['gain'])>0 and L-U==F(t['gap'])>0
assert (L-U)/(L-Lglob)==F(t['outside_mixture_weight_zero_T'])
H=json.loads(Path('qmbl_honeycomb_hex_entropy/rows.json').read_text())[1]
s=F(H['s_upper']);beta=F(H['beta']);T=F(t['strict_hex_entropy_T']);assert F(H['class_floor'])==L and T*beta/3<1
assert L-T*s>U and L-T*s-U==F(t['hex_margin']) and L-(T+F(1,10**9))*s<=U
assert L-F(t['strict_simple_entropy_T'])*F(7,10)>U
assert T/F('0.00256569')>F(224,100)
print('independent depth≥7 sufficient T',T,'prior',H['strict_T'],'old simple .00256569','conditional outside weight',(L-U)/(L-Lglob),'strict margin',L-T*s-U)
print('PASS')
