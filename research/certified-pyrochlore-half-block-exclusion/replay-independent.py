import itertools,time,collections
from functools import lru_cache
OPS=[(p,s) for p in itertools.permutations(range(4)) for s in(-1,1)]
def nei(v):
 # Independent diamond line graph: v is integer midpoint of edge (v-e_i,v+e_i).
 assert sum(v)==1 and sum(x%2 for x in v)==1
 i=next(i for i,x in enumerate(v) if x%2)
 A=list(v);A[i]-=1;B=list(v);B[i]+=1
 out=set()
 for j in range(4):
  u=A.copy();u[j]+=1
  w=B.copy();w[j]-=1
  out.update((tuple(u),tuple(w)))
 out.remove(v);assert len(out)==6
 return tuple(sorted(out))
@lru_cache(None)
def nn(v):return nei(v)
def trans(v):
 i=next(i for i,x in enumerate(v)if x%2)
 a=list(v);a[i]-=1
 assert all(x%2==0 for x in a) and sum(a)==0
 return tuple(a)
def canon(S):
 best=None
 for p,s in OPS:
  Y=sorted((s*v[p[0]]+1-s,s*v[p[1]],s*v[p[2]],s*v[p[3]]) for v in S)
  T=trans(Y[0]);q=tuple(tuple(x-y for x,y in zip(v,T)) for v in Y)
  if best is None or q<best:best=q
 return best

import base64,hashlib,json,math,resource
import numpy as np
# Nearest-neighbour spin-1/2 pyrochlore, exact induced-cluster floors.
# 4H is integer. For every cluster with n<=10 show 250*(4H)+468*n I>=0.
@lru_cache(None)
def graph_order(n,E):
    # Relabel by invariant colour refinement, breaking remaining ties by index.
    # Any identical result is an explicit graph isomorphism; dedup needs no
    # assumption that refinement separates all isomorphism classes.
    nb=[[] for _ in range(n)]
    for a,b in E:nb[a].append(b);nb[b].append(a)
    c=tuple(len(z) for z in nb)
    while True:
        keys=[(c[i],tuple(sorted(c[j] for j in nb[i]))) for i in range(n)]
        d={k:i for i,k in enumerate(sorted(set(keys)))}
        cc=tuple(d[k] for k in keys)
        if len(set(cc))==len(set(c)):c=cc;break
        c=cc
    order=sorted(range(n),key=lambda i:(c[i],i));at={i:j for j,i in enumerate(order)}
    return tuple(sorted(tuple(sorted((at[a],at[b]))) for a,b in E))
@lru_cache(None)
def sector(n):
    v=np.array([sum(1<<i for i in p) for p in itertools.combinations(range(n),n//2)],np.int64)
    lookup=np.full(1<<n,-1,np.int64);lookup[v]=np.arange(len(v))
    return v,lookup
proofs={}
def certify(n,E):
    k=(n,graph_order(n,E))
    if k in proofs:return proofs[k]
    E=k[1];v,lookup=sector(n);m=len(v)
    H=np.zeros((m,m),np.int64);rows=np.arange(m)
    # 4 S_i dot S_j=2 times exchange permutation minus I. Alternate construction.
    for a,b in E:
        mask=((v>>a)^(v>>b))&1
        ix=lookup[v^(mask*((1<<a)+(1<<b)))]
        assert (ix>=0).all() and len(set(ix))==m
        H[rows,ix]+=2;H[rows,rows]-=1
    assert np.array_equal(H,H.T)
    A=250*H;A[rows,rows]+=468*n
    # Float Cholesky only proposes an integer factor (shift one unit).
    # Every product/summation below is EXACT: absolute dot sums <= max row
    # squared norm <2^53 by integer Cauchy-Schwarz; float64 multiplication
    # and summation therefore exact for these integer operands/results.
    L=np.linalg.cholesky(A.astype(float)-np.eye(m))
    SCALE=1<<18;U=np.rint(L*SCALE).astype(np.int64)
    assert np.isfinite(L).all() and m*int(np.abs(U).max())**2<2**63
    norm=int((U*U).sum(1).max());assert norm<2**53
    G=np.einsum('ik,jk->ij',U,U,optimize=False,dtype=np.int64);assert int(np.abs(G).max())<=norm
    assert int(np.abs(A).max())*SCALE**2+norm<2**63
    R=A*SCALE**2-G
    assert np.array_equal(R,R.T) and (m+2)*int(np.abs(R).max())<2**63
    diag=np.diag(R);gap=int((2*diag-np.abs(R).sum(1)).min());assert gap>0
    proofs[k]=gap
    return gap
C={canon([(1,0,0,0)])}
t0=time.monotonic();global_gap=2**62
for n in range(1,11):
    start=time.monotonic();old=len(proofs);gap=min(certify(n,tuple((i,j) for i in range(n) for j in range(i+1,n) if S[j] in nn(S[i]))) for S in sorted(C))
    global_gap=min(global_gap,gap)
    print("n",n,"shapes",len(C),"new graph certificates",len(proofs)-old,"min integer row surplus",gap,"seconds",time.monotonic()-start,flush=True)
    if n==10:break
    start=time.monotonic();D=set()
    for S in C:
        N=set(v for u in S for v in nn(u))-set(S)
        for v in N:D.add(canon((*S,v)))
    C=D;print("growth seconds",time.monotonic()-start,flush=True)
print("all cluster certificates",len(proofs),"global residual row surplus",global_gap,flush=True)
print("elapsed",time.monotonic()-t0,"RSS_KiB",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
print(json.dumps({"cluster_size_max":10,"cluster_energy_per_site_lower":"-117/250","unrestricted_upper":"-4886423/10000000","positive_restricted_gap_per_site":"206423/10000000"}))
