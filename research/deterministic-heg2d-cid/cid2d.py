"""Restricted momentum-space CID, N=14 (7+7), periodic simple-cubic HEG.
Float eigenvalue exploratory; rational contraction certification independent.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
os.environ.setdefault("OMP_NUM_THREADS","1")
import itertools,itertools as it,sys,time,math
from fractions import Fraction
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from collections import defaultdict
R2=int(sys.argv[1]) if len(sys.argv)>1 else 3
dim=int(sys.argv[2]) if len(sys.argv)>2 else 3
N=int(sys.argv[3]) if len(sys.argv)>3 else 18
n=N//2
k=sorted([p for p in it.product(range(-math.isqrt(R2),math.isqrt(R2)+1),repeat=dim) if sum(x*x for x in p)<=R2],key=lambda p:(sum(x*x for x in p),p))
K=len(k);orb=[(s,p) for s in range(2) for p in k]
refocc=tuple(range(n))+tuple(range(K,K+n))
ref=sum(1<<i for i in refocc)
def norm(p): return sum(x*x for x in p)
def diff(i,j): return norm(tuple(a-b for a,b in zip(orb[i][1],orb[j][1])))
def same(i,j): return orb[i][0]==orb[j][0]
groups=defaultdict(list)
for i,j in it.combinations(range(2*K),2):
    groups[(orb[i][0]+orb[j][0],tuple(a+b for a,b in zip(orb[i][1],orb[j][1])))].append((i,j))
group_by_pair={pair:g for g in groups.values() for pair in g}
V=lambda i,j: (1/diff(i,j) if dim==3 else 1/math.sqrt(diff(i,j))) if diff(i,j) else 0.
def amp(a,b,i,j):
    # <ab||ij>, sorted pairs
    return (V(a,i) if same(a,i) and same(b,j) else 0.)-(V(a,j) if same(a,j) and same(b,i) else 0.)
def occ(det): return [i for i in range(2*K) if (det>>i)&1]
def annih(det,i): return det^(1<<i),(-1 if (det & ((1<<i)-1)).bit_count()%2 else 1)
def create(det,i): return annih(det,i)
dets={ref}
for i,j in it.combinations(refocc,2):
    for a,b in group_by_pair[i,j]:
        if ((ref>>a)&1) or ((ref>>b)&1): continue
        dets.add(ref^(1<<i)^(1<<j)^(1<<a)^(1<<b))
dets=[ref]+sorted(dets-{ref}); idx={d:i for i,d in enumerate(dets)}
print("orbitals",2*K,"CID dim",len(dets),flush=True)
tr=[];tc=[];tv=[];vr=[];vc=[];vv=[]
for col,det in enumerate(dets):
    o=occ(det)
    tr.append(col);tc.append(col);tv.append(sum(norm(orb[i][1]) for i in o))
    vr.append(col);vc.append(col);vv.append(-sum(V(i,j) for i,j in it.combinations(o,2) if same(i,j)))
    for i,j in it.combinations(o,2):
        tmp,s1=annih(det,i);tmp,s2=annih(tmp,j)
        for a,b in group_by_pair[i,j]:
            if ((tmp>>a)&1) or ((tmp>>b)&1):continue
            # exclude diag; pair list sorted same convention c^dag_a c^dag_b c_j c_i
            dd,s3=create(tmp,b);dd,s4=create(dd,a)
            row=idx.get(dd,-1)
            if row<=col:continue
            value=amp(a,b,i,j)*s1*s2*s3*s4
            if value:
                vr.extend((row,col));vc.extend((col,row));vv.extend((value,value))
    if col and col%5000==0: print(col,flush=True)
T=coo_matrix((tv,(tr,tc)),shape=(len(dets),len(dets))).tocsr()
Vmat=coo_matrix((vv,(vr,vc)),shape=T.shape).tocsr()
print("matrix ready",Vmat.nnz,flush=True)
for rs in (0.1,0.5,1.,2.):
    L=(4*math.pi*N/3)**(1/3)*rs if dim==3 else math.sqrt(math.pi*N)*rs
    tc=2*math.pi**2/L**2
    vc=1/(math.pi*L) if dim==3 else 1/L
    xi=-2.837297479480619/L if dim==3 else -3.900264920001955/L
    H=tc*T+vc*Vmat
    start=np.random.default_rng(20261224).normal(size=H.shape[0])
    e,vec=eigsh(H,k=1,which="SA",tol=2e-10,v0=start)
    residual=np.linalg.norm(H@vec[:,0]-e[0]*vec[:,0])/N
    print("residual_Ha_per_e",residual,flush=True)
    print("rs",rs,"HF",H[0,0]/N+xi/2,"CID",e[0]/N+xi/2,"gain",(H[0,0]-e[0])/N,flush=True)
    if "--no-save" not in sys.argv:
        np.savez_compressed(f"cid_{dim}d_N{N}_cut{R2}_rs{rs}.npz",vec=vec[:,0],dets=np.array([str(d) for d in dets]),basis=np.array(k),rs=rs)
