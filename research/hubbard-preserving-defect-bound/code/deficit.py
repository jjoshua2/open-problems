import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from sectors import build
from collections import deque

def stoq_gauge(states,K):
    N=len(states)
    Kc=K.tocoo()
    adj=[[] for _ in range(N)]
    bad=0
    for r,c,val in zip(Kc.row,Kc.col,Kc.data):
        if r<=c or val==0: continue
        target=-1 if val>0 else 1
        adj[r].append((c,target)); adj[c].append((r,target))
    phase=np.zeros(N,dtype=int)
    for s in range(N):
        if phase[s]: continue
        phase[s]=1
        dq=deque([s])
        while dq:
            u=dq.popleft()
            for v,t in adj[u]:
                want=phase[u]*t
                if phase[v]==0:
                    phase[v]=want; dq.append(v)
                elif phase[v]!=want:
                    bad+=1
    return phase,bad

for L,bc,U in [(6,'P',2.5),(6,'P',5.0),(6,'O',2.0),(10,'P',2.0),(8,'O',6.0)]:
    states,Dv,K,Kp=build(L,bc)
    ph,bad=stoq_gauge(states,K)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=1,which='SA',tol=1e-10); v=v[:,0]*ph
    if v.sum()<0: v=-v
    Kpg=Kp.multiply(ph[:,None]).multiply(ph[None,:]).tocoo()
    deficit=0.0
    for r,c,val in zip(Kpg.row,Kpg.col,Kpg.data):
        if r<=c: continue
        deficit += (v[r]-v[c])**2 * abs(val)
    deg=np.diff(Kp.indptr).astype(float)
    D=float(np.dot(v*v,Dv)); ad=float(np.dot(v*v,deg)); kp=abs(float(v@Kp@v))
    print(bc,L,U,'bad',bad,'deg',round(ad,5),'|Kp|',round(kp,5),'deficit',round(deficit,5),'deg-|Kp|',round(ad-kp,5),'deg-2D',round(ad-2*D,5),'deficit-(deg-2D)',round(deficit-(ad-2*D),5))
