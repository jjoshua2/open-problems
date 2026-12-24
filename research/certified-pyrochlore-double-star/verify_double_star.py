"""Independent integer-only proof checker. No optimization or floating eigensolvers."""
import numpy as np
from itertools import combinations, product
from collections import Counter
from fractions import Fraction
from pathlib import Path

def geometry(ext):
 A=np.array([(0,4,4),(4,0,4),(4,4,0)],dtype=np.int64)
 T=np.array([(1,1,1),(1,3,3),(3,1,3),(3,3,1)],dtype=np.int64)
 pos=np.array([np.array(c)@A+t for c in product(*(range(n) for n in ext)) for t in T])
 shifts=np.array([np.array(c)@(np.array(ext)[:,None]*A) for c in product((-1,0,1),repeat=3)])
 hits=sum((np.sum((pos[None,:,:]-pos[:,None,:]+d)**2,axis=-1)==8).astype(int) for d in shifts)
 n=len(pos);assert hits.max()==1 and np.all(hits.sum(axis=1)==6)
 edges={(i,j) for i in range(n) for j in range(i+1,n) if hits[i,j]}
 tets=set()
 for a in range(n):
  for b,c,d in combinations(np.flatnonzero(hits[a]),3):
   if hits[b,c] and hits[b,d] and hits[c,d]:tets.add(tuple(sorted((a,b,c,d))))
 assert len(tets)==n//2 and Counter(e for t in tets for e in combinations(t,2))==Counter(edges)
 ts={t:set(t) for t in tets};near={t:[u for u in ts if u!=t and ts[u]&ts[t]] for t in ts}
 assert all(len(v)==4 for v in near.values())
 emb=0; cover=Counter()
 for t in sorted(ts):
  for u in near[t]:
   if u<t:continue
   assert len(ts[t]&ts[u])==1
   outers=[v for v in near[t] if v!=u]+[v for v in near[u] if v!=t]
   assert len(set(outers))==6
   inner=ts[t]|ts[u]; leaves=[];links=[]
   for o in outers:
    assert len(ts[o]&inner)==1
    links+=list(ts[o]&inner);leaves+=[i for i in ts[o] if i not in inner]
   if len(set(links))!=6 or len(set(leaves))!=18 or len(inner)!=7: continue # discard self-overlap on narrow tori
   emb+=1
   for r,w in [(t,37),(u,37)]+[(o,10) for o in outers]:
    cover.update({e:w for e in combinations(r,2)})
 assert emb>0 and set(cover)==edges and all(v*n==268*emb for v in cover.values())
 assert len(set(cover.values()))==1
 return n,emb,len(edges),next(iter(cover.values()))

def matrix():
 # Build independently by bit enumeration; 13 spin halves; fixed total magnetization -1/2.
 n=13
 basis=[x for x in range(1<<n) if x.bit_count()==6]
 # Witness ordering equals lexicographic combinations order, not numerical bit order.
 basis.sort(key=lambda x:tuple(i for i in range(n) if x>>i&1))
 lookup={x:i for i,x in enumerate(basis)}
 edges=[(i,j,37) for sites in [[0,1,2,3],[0,4,5,6]] for i,j in combinations(sites,2)]+[(i,i+6,10) for i in range(1,7)]
 M=np.zeros((len(basis),len(basis)),dtype=np.int64)
 for c,x in enumerate(basis):
  M[c,c]=441300
  for i,j,w in edges:
   flip=((x>>i)&1)!=((x>>j)&1)
   M[c,c]+=1000*w*(-1 if flip else 1)
   if flip:M[lookup[x^(1<<i)^(1<<j)],c]+=2000*w
 assert np.array_equal(M,M.T)
 return M

def proof():
 M=matrix();R=np.load(Path(__file__).with_name('double_star_R.npy'),allow_pickle=False)
 assert R.dtype==np.int64 and R.shape==M.shape
 # Bound every partial sum (Cauchy-Schwarz), so exact int64 multiply can't overflow.
 limit=max(sum(int(x)**2 for x in r) for r in R)
 scale=2**15
 assert limit<2**63
 assert int(np.max(np.abs(M)))*scale**2+limit<2**63
 Q=R@R.T # actual integer accumulation, no floating point arithmetic
 D=M*scale**2-Q
 assert np.array_equal(D,D.T)
 assert int(np.max(np.abs(D)))*len(D)<2**63
 margin=min(int(D[i,i])-sum(abs(int(D[i,j])) for j in range(len(D)) if j!=i) for i in range(len(D)))
 assert margin>0
 print('exact PSD checked:',len(M),'max outer product row norm²',limit,'margin',margin,flush=True)
 # cluster energy -6213/400 and all embeddings weight 268/10 per bond.
 print('E/site >=',Fraction(-6213,400)/Fraction(268,10),flush=True)

if __name__=='__main__':
 for ext in [(2,2,3),(2,2,4),(2,2,6),(2,4,6),(3,3,3),(4,4,4)]: print(ext,geometry(ext),flush=True)
 proof()
