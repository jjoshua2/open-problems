from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import json,hashlib
A=Path('/tmp/ap16_weighted_six_lower')
g=F(3,2);lam=F(-341,1000)
# Immutable archived source bytes, including all split parts and original archive reconstruction.
for r in json.loads((A/'source-receipt.json').read_text()):
 b=(A/r['file']).read_bytes()
 assert len(b)==r['bytes'] and hashlib.sha256(b).hexdigest()==r['sha256']
 assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==r['blob']
assert b''.join((A/f'part{i:02}').read_bytes() for i in range(3))==(A/'original.tar.gz').read_bytes()
assert hashlib.sha256((A/'original.tar.gz').read_bytes()).hexdigest()=='42486f2825cae1a38f1984d2d12b2e7eb9705b6851b45c3f35458a8feb2a3d0e'
src=json.loads((A/'official-ap16.json').read_text());assert src['model']=='Holstein' and src['n_sites']==16 and src['boundary']=='A'
assert src['params']['N']==8 and src['params']['spinless'] and (src['params']['t'],src['params']['w'],F(str(src['params']['g'])))==(1,1,g)
W=[12,17,21,21,17,12];T=[10,23,34,23,10];assert sum(W)==sum(T)==100
for n in [1,2,3]:
 d=json.load(open(f'qmbl_holstein_adaptive/piece_n{n}_witness.json'))
 assert d['n']==n and F(d['lam'])==lam and F(d['g'])==g
 assert list(map(F,d['W']))==[F(x,100) for x in W] and list(map(F,d['T']))==[F(x,100) for x in T]
print('source and all three fixed archived W/T/g/lambda witnesses match')
# Particle-hole: transformed local monomial coefficients (b†b, b+b†, constant).
# n -> 1-n; b -> -b-g. Identity exact for both occupancies.
for occ in [0,1]:
 t=(F(1),g-g*(1-occ),g*g-2*g*g*(1-occ)+g*g*(1-occ))
 assert t==(1,g*occ,g*g*occ)
# On sorted local Fock masks, staggered PH maps each basis vector to its complement with phase +1:
# annihilate occupied original slots from highest to lowest on full mask, multiply (-1)^i factor.
def parity(x):return -1 if x.bit_count()%2 else 1
def fermhop(m,i,j):
 assert m>>i&1 and not(m>>j&1)
 u=m^(1<<i);return u|(1<<j),parity(m&((1<<i)-1))*parity(u&((1<<j)-1))
local=Counter()
for m in range(64):
 v=63;s=1
 for i in reversed(range(6)):
  if m>>i&1:
   s*=(-1)**i*parity(v&((1<<i)-1));v^=1<<i
 assert s==1 and v==63^m
 assert v.bit_count()==6-m.bit_count()
 for i in range(5):
  for j,k in [(i,i+1),(i+1,i)]:
   if m>>j&1 and not(m>>k&1):
    v,s=fermhop(m,j,k);u,t=fermhop(63^m,k,j);assert u==63^v and s==t==1;local[m.bit_count()]+=1
print('PH all 64 local determinant phases/charges and hopping checked',dict(local))
# Explicit finite cyclic coverage. Physical AP seam sign minus relative to hopping.
L=16;site=[0]*L;edge=[0]*L;sign=[1]*15+[-1];windows=[]
for start in range(L):
 sites=[(start+i)%L for i in range(6)]
 for j,h in enumerate(sites):site[h]+=W[j]
 for j,h in enumerate(sites[:-1]):edge[h]+=T[j]*sign[h]
 windows.append(sites)
assert site==[100]*16 and edge==[100*x for x in sign]
masks=[m for m in range(1<<16) if m.bit_count()==8]
assert len(masks)==12870
# For every window, compute wedge permutation signs from inversion bitsets.
checks=seams=0;charges=Counter()
for sites in windows:
 order=sites+[j for j in range(16) if j not in sites];rank={v:i for i,v in enumerate(order)}
 inv=[sum(1<<j for j in range(i+1,16) if rank[i]>rank[j]) for i in range(16)]
 eta=[1]
 for j in sites[:-1]:eta.append(eta[-1]*sign[j])
 gm=sum(1<<site for site,v in zip(sites,eta) if v<0)
 def phase(m):
  par=(m&gm).bit_count()
  for i in range(16):
   if m>>i&1:par+=(m&inv[i]).bit_count()
  return (-1)**(par%2)
 pp={m:phase(m) for m in masks}
 for m in masks:
  localm=sum(((m>>h)&1)<<i for i,h in enumerate(sites));charges[localm.bit_count()]+=1
  for j in range(5):
   a,b=sites[j:j+2]
   for i,k in [(a,b),(b,a)]:
    if m>>i&1 and not(m>>k&1):
     u,s=fermhop(m,i,k)
     # physical matrix -sign[a] times CAR, conjugated by wedge+gauge phases.
     assert -sign[a]*s*pp[m]*pp[u]==-1
     locout,ls=fermhop(localm,rank[i],rank[k]);assert ls==1
     assert locout==sum(((u>>h)&1)<<i for i,h in enumerate(sites))
     checks+=1;seams+=int(a==15)
# weighted total density exactly N on every fixed-N mask
assert all(sum(site[i] for i in range(16) if m>>i&1)==800 for m in masks)
assert checks==549120 and seams==34320 and set(charges)==set(range(7))
print('literal finite windows unsigned site weights',site,'signed edge weights',edge,'CAR checks',checks,'seams',seams,'all charges',dict(charges))
L=16*lam-g*g*8;old=F('-23.9799300976');U=F('-22.541861316752')
assert L==F('-23.456') and L-old==F('.5239300976') and U-L==F('.914138683248')
print('exact finite L',L,'gain',L-old,'U',U,'width',U-L)
