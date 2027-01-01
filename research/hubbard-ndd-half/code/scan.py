import numpy as np, itertools, sys
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

def popcount(x):
    return bin(x).count('1')

def build(L, bc, nup, ndn):
    ups=[u for u in range(1<<L) if popcount(u)==nup]
    dns=[d for d in range(1<<L) if popcount(d)==ndn]
    states=[(u,d) for u in ups for d in dns]
    idx={s:i for i,s in enumerate(states)}
    bonds=[(i,i+1) for i in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    Dv=np.array([popcount(u&d) for u,d in states], dtype=np.int16)
    Ndd=np.zeros(len(states))
    ends=np.zeros(len(states))
    for n,(up,dn) in enumerate(states):
        defect=[]
        for i in range(L):
            o=((up>>i)&1)+((dn>>i)&1)
            defect.append(o!=1)
        Ndd[n]=sum(1 for i,j in bonds if defect[i] and defect[j])
        ends[n]=int(defect[0])+int(defect[-1])
    rows=[]; cols=[]; vals=[]
    for n,(up,dn) in enumerate(states):
        for (i,j) in bonds:
            for spin in (0,1):
                occ=(up,dn)[spin]
                for a,b in ((i,j),(j,i)):
                    if (occ>>a)&1 and not ((occ>>b)&1):
                        new=occ ^ (1<<a) ^ (1<<b)
                        lo,hi=min(a,b),max(a,b)
                        mask=((1<<hi)-1) ^ ((1<<(lo+1))-1)
                        sign=-1 if popcount(occ&mask)%2 else 1
                        t=(new,dn) if spin==0 else (up,new)
                        rows.append(idx[t]); cols.append(n); vals.append(sign)
    N=len(states)
    K=coo_matrix((vals,(rows,cols)),shape=(N,N)).tocsr()
    return Dv, Ndd, ends, K

def gs(K, Dv, U, k=2):
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    kk=min(k, H.shape[0]-1)
    e,v=eigsh(H,k=kk,which='SA',tol=1e-10)
    order=np.argsort(e)
    return e[order], v[:,order]

def ratio(v, Ndd, Dv):
    w=v*v
    D=float(np.dot(w,Dv))
    nd=float(np.dot(w,Ndd))
    return nd, D, (nd/D if D>1e-14 else float('nan'))

if __name__=='__main__':
    cases=[]
    # even chains, Sz=0
    for L in range(4,13,2):
        for bc in ('O','P'):
            cases.append((L,bc,L//2,L//2))
    # odd open, Sz=1/2 ; odd periodic, scan spin sectors with Nup+Ndn=L
    for L in range(3,12,2):
        cases.append((L,'O',(L+1)//2,(L-1)//2))
        for nup in range((L+1)//2, L+1):
            ndn=L-nup
            if ndn<0: continue
            cases.append((L,'P',nup,ndn))
    Us=[0,0.25,0.5,1,1.5,2,3,4,6,8,12,16,24,40]
    for L,bc,nup,ndn in cases:
        Dv,Ndd,ends,K=build(L,bc,nup,ndn)
        dim=len(Dv)
        worst=(9,None)
        rows=[]
        for U in Us:
            if dim==1:
                continue
            e,v=gs(K,Dv,U,k=2)
            nd,D,r=ratio(v[:,0],Ndd,Dv)
            gap=float(e[1]-e[0]) if len(e)>1 else float('nan')
            # if degenerate, also check the other vector and a mixture
            extra=''
            if gap<1e-7:
                nd2,D2,r2=ratio(v[:,1],Ndd,Dv)
                mix=(v[:,0]+v[:,1])/np.sqrt(2)
                ndm,Dm,rm=ratio(mix,Ndd,Dv)
                extra=f' DEG gap={gap:.2e} r2={r2:.4f} rmix={rm:.4f}'
            rows.append((U,r,nd,D,gap,float(e[0]),extra))
            if r<worst[0]:
                worst=(r,U)
        print(f'{bc}{L} nup={nup} ndn={ndn} dim={dim} minratio={worst[0]:.6f} at U={worst[1]}', flush=True)
        for U,r,nd,D,gap,en,extra in rows:
            print(f'  U={U:5} r={r:.6f} Ndd={nd:.5f} D={D:.5f} gap={gap:.3e} E={en:.6f}{extra}', flush=True)
