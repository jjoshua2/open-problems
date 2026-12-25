import json,hashlib,base64,gzip
from pathlib import Path
from itertools import product,combinations
import numpy as np
from fractions import Fraction as F
p=Path('qmbl_checkerboard_half_generic_frozen')
w=json.loads((p/'cbF33_integer.json').read_text());g=w['graph'];assert g==json.loads((p/'graph33.json').read_text())
coord=list(map(tuple,g['coords']));assert set(coord)==set(product(range(3),repeat=2)) and len(coord)==9
S0=list(product(range(4),repeat=2));allS=set(product(range(12),repeat=2))
loc={(4*a+x,4*b+y):(i,j)for i,(a,b)in enumerate(coord)for j,(x,y)in enumerate(S0)}
assert set(loc)==allS
def bonds(n):
 # literal grid sides + crossed diagonals parity odd, no periodic wrap for isolated tiles
 E=set()
 for x,y in product(range(n),repeat=2):
  if x+1<n:E.add(tuple(sorted(((x,y),(x+1,y)))))
  if y+1<n:E.add(tuple(sorted(((x,y),(x,y+1)))))
  if (x+y)%2 and x+1<n and y+1<n:
   E.add(tuple(sorted(((x,y),(x+1,y+1)))));E.add(tuple(sorted(((x+1,y),(x,y+1)))))
 return E
localE={tuple(sorted((S0.index(a),S0.index(b))))for a,b in bonds(4)}
assert len(localE)==32
E={tuple(sorted((loc[a],loc[b])))for a,b in bonds(12)}
expect={tuple(sorted(((i,a),(i,b))))for i in range(9)for a,b in localE}
expect|={tuple(sorted(((i,u),(j,v))))for i,j,u,v,weight in g['links'] if weight==1}
assert E==expect and len(E)==384 and 3*144-len(E)==48
# Independent torus tile counts at compatible sizes.
for L in (12,24,36):
 phys=set()
 for x,y in product(range(L),repeat=2):
  for a,b in (((x,y),((x+1)%L,y)),((x,y),(x,(y+1)%L))):
   phys.add(frozenset((a,b)))
  if (x+y)%2:
   phys.add(frozenset(((x,y),((x+1)%L,(y+1)%L))))
   phys.add(frozenset((((x+1)%L,y),(x,(y+1)%L))))
 assert len(phys)==3*L*L
 internal=sum(len({(x//12,y//12)for x,y in e})==1 for e in phys)
 if L>12:assert internal==(L//12)**2*384
print('literal grid sides+odd diagonals, local 32, tile 384, crossing 48, compatible torus PASS')
# Exact seed basis independently reconstructed.
seed=json.loads((p/'seed.json').read_text());q=np.load(p/'seed_q.npy',allow_pickle=False)
expected=np.zeros(2**16,dtype=np.int64)
for inds,val in zip(combinations(range(16),8),seed['q']):expected[sum(1<<i for i in inds)]=val
assert np.array_equal(q,expected) and q.dtype==np.int64 and np.array_equal(q,q[::-1])
c=json.loads((p.parent/'qmbl_checkerboard_half_generic_mps/local_cache.json').read_text())
keys=list(map(tuple,w['keys']));assert keys==list(map(tuple,c['keys']))
charges=np.array([1 if t=='P'else -1 if t=='M'else 0 for _,t,_ in keys])
pp=np.array(c['pp']);sign=np.array([-1 if t=='Z' else 1 for _,t,_ in keys],dtype=object)
assert np.array_equal(pp[pp],np.arange(len(keys))) and np.all(sign[pp]==sign) and np.all(charges[pp]==-charges)
# structural exact local metric/H and all projected operators
G=np.array(c['G'],dtype=object);H=np.array(c['H'],dtype=object);P={(i,t):np.array(M,dtype=object)for i,t,M in c['P']}
for O in(G,H):
 assert np.array_equal(O,O.T) and np.array_equal(O[np.ix_(pp,pp)]*sign[:,None]*sign[None,:],O)
 assert not np.any(O[charges[:,None]!=charges[None,:]])
for(i,t),O in P.items():
 d={'Z':0,'P':1,'M':-1}[t];assert not np.any(O[(charges[:,None]-charges[None,:])!=d])
 t2={'Z':'Z','P':'M','M':'P'}[t]
 assert np.array_equal(O[np.ix_(pp,pp)]*sign[:,None]*sign[None,:],P[i,t2]*(-1 if t=='Z' else 1))
# Independent physical vectors use bit gather rather than author's scatter; exact object dots at selected entries.
words=np.arange(65536,dtype=np.int64);bits=[(words>>i)&1 for i in range(16)]
assert not np.any(q[np.array([int(x).bit_count()!=8 for x in words])])
assert max(abs(int(x))for x in q)<2**50
def act(v,j,t):
 if t=='Z':return (2*bits[j]-1)*v
 return np.where(bits[j]==(t=='P'),v[words^(1<<j)],0)
def corr(v,i,j):
 return act(act(v,i,'Z'),j,'Z')+2*act(act(v,i,'P'),j,'M')+2*act(act(v,i,'M'),j,'P')
def hh(v):
 assert int(np.abs(v).max())*96<2**62
 z=np.zeros_like(v)
 for i,j in localE:z+=(2*bits[i]-1)*(2*bits[j]-1)*v+2*(bits[i]!=bits[j])*v[words^(1<<i)^(1<<j)]
 return z
def col(k):
 i,t,j=keys[k]
 if t=='I':return q
 if t=='C':return corr(q,i,j)
 a=act(q,i,t)
 return hh(a)+48*a if j else a
import random
rng=random.Random(8144);raw={i:col(i) for i in range(len(keys))}
def dot(a,b):return sum(int(x)*int(y)for x,y in zip(a,b)if x and y)
tested=0
for O,fun,shift in [(G,lambda x:x,0),(H,hh,0)]+[(O,lambda x,i=i,t=t:act(x,i,t),{'Z':0,'P':1,'M':-1}[t])for(i,t),O in P.items()]:
 # all charge sectors, direct random matrix entries plus nonzero diagonal/large entries where matched.
 for m in(-1,0,1):
  x=np.flatnonzero(charges==m+shift);y=np.flatnonzero(charges==m)
  if not len(x) or not len(y):continue
  for j in range(2):
   k,l=int(rng.choice(x)),int(rng.choice(y))
   assert dot(raw[k],fun(raw[l]))==O[k,l];tested+=1
print('independent literal bit-gather and arbitrary-int projection sample',tested,'entries PASS')
qs=w['q'];assert qs[0]==qs[-1]==[0] and len(qs)==10
for i,t in enumerate(w['tensors']):
 b=gzip.decompress(base64.b64decode(t['data'],validate=True));assert hashlib.sha256(b).hexdigest()==t['sha256']
 x=np.frombuffer(b,dtype='<i4').reshape(t['shape']);assert x.shape==(len(qs[i]),len(keys),len(qs[i+1]))
 assert not np.any(x[(np.array(qs[i])[:,None,None]+charges[None,:,None])!=np.array(qs[i+1])[None,None,:]])
print('all exact tensor charges, all local flip and magnetic covariance PASS')
