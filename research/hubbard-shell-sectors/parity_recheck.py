"""Cross-check every numerical reference in the two spin-swap blocks.
Independent construction via signed ordered lists, matrix-free product action.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from argparse import ArgumentParser
import csv
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator,eigsh
from cases import train,test,targets
def setup(s):
    K=s.one_body()
    n=s.n
    cfg=list(combinations(range(len(K)),n))
    lookup={x:i for i,x in enumerate(cfg)}
    T=np.zeros((len(cfg),len(cfg)))
    occupancy=np.zeros((len(cfg),len(K)))
    for c,x in enumerate(cfg):
        occupancy[c,list(x)]=1.
        for i,a in enumerate(x):
            yz=x[:i]+x[i+1:]
            for b in np.flatnonzero(K[:,a]):
                if b in yz: continue
                j=sum(k<b for k in yz)
                r=lookup[tuple(sorted((*yz,b)))]
                T[r,c]+=(-1)**(i+j)*K[b,a]
    assert np.all(T==T.T)
    return csr_matrix(T),occupancy@occupancy.T

def run(s):
    dst=Path('work/check')/(s.label()+'.csv')
    if dst.exists():return s.label()+' cached'
    T,d=setup(s)
    B=len(d)
    rows=[]
    for parity in [1,-1]:
        rr,cc=np.triu_indices(B,0 if parity==1 else 1)
        off=rr!=cc
        mult=np.where(off,np.sqrt(0.5),1.)
        def kinetic(v):
            x=np.zeros_like(d)
            y=v*mult
            x[rr,cc]=y
            x[cc,rr]=parity*y
            t=T@x
            return (t[rr,cc]+parity*t[cc,rr])/mult
        op=LinearOperator((len(rr),)*2,matvec=kinetic,dtype=float)
        for u in targets:
            Ud=u*d[rr,cc]
            H=LinearOperator(op.shape,matvec=lambda x: kinetic(x)+Ud*x,dtype=float)
            v0=np.random.default_rng(398+u+parity).standard_normal(len(rr))
            vals,vecs=eigsh(H,k=1,v0=v0,which='SA',tol=1e-10)
            residual=np.linalg.norm(H@vecs[:,0]-vals[0]*vecs[:,0])
            assert residual<2.e-8
            rows.append(dict(graph=s.label(),U=u,parity=parity,energy=vals[0],residual=residual))
    with dst.open('w') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
    return s.label()
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--jobs',type=int,default=2)
    a=ap.parse_args()
    Path('work/check').mkdir(exist_ok=True,parents=True)
    # Start longer cases first.
    graphs=sorted(train+test,key=lambda s:-(s.n+s.x*s.y))
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        for f in as_completed([pool.submit(run,g) for g in graphs]):
            print(f.result(),flush=True)
