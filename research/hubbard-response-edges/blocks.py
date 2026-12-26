"""One spin-pure, doublon-resolved block basis for a sweep of couplings. Run here."""
from itertools import combinations,product
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import null_space,eigh
from gap_holdout import Graph,designs,train,test
from models import kinetic,Model
from scan_spin import curves
from analyze import save

U_LIST=(2,6,11,20)

def graphs():
    out=[]
    for lx,ly,bcs,ns in [(3,3,['AO','PO','OO'],[2,3,4]),(4,3,['PP','AO','PO','OO'],[2,3]),
                         (4,4,['AP','AO','PO'],[2])]:
        out.extend(Graph(lx,ly,b,n,t) for b,n,t in product(bcs,ns,[-.35 if (lx,ly)==(4,3) else -.17,.17]))
    assert len(set(out))==len(out)==40 and not set(out)&set(train+test+designs())
    return out

def shell(w,k):
    if not k:return [()]
    frozen=tuple(np.flatnonzero(w<w[k-1]-1.e-8))
    active=np.flatnonzero(abs(w-w[k-1])<1.e-8)
    return [frozen+t for t in combinations(active,k-len(frozen))]

def highest(up,dn):
    # S+ in the orthonormal spatial orbital basis, ordered up before down.
    pairs=list(product(up,dn))
    images={}
    for col,(p,q) in enumerate(pairs):
        for k,h in enumerate(q):
            if h in p:continue
            key=(tuple(sorted(p+(h,))),q[:k]+q[k+1:])
            images.setdefault(key,np.zeros(len(pairs)))[col]=(-1)**(len(p)+k+sum(i<h for i in p))
    if not images:return np.eye(len(pairs))
    R=np.stack(list(images.values()))
    C=null_space(R,rcond=1.e-11)
    assert C.shape[1] and np.linalg.norm(R@C)<1.e-10
    return C

def sector(g,S):
    K=g.one_body()
    w,V=np.linalg.eigh(K)
    a,b=g.n+S,g.n-S
    ou,p,tu=kinetic(K,a)
    od,q,td=kinetic(K,b)
    left,right=shell(w,a),shell(w,b)
    C=highest(left,right)
    def det(occ,columns):
        return np.stack([np.linalg.det(V[:,cols][occ]) for cols in columns],1)
    P=np.kron(det(ou,left),det(od,right))@C
    d=np.bitwise_count(p[:,None]&q[None,:]).ravel().astype(int)
    T=sparse.kronsum(td,tu,format='csr')
    free=w[:a].sum()+w[:b].sum()
    assert np.linalg.norm(P.T@P-np.eye(P.shape[1]))<1.e-9
    assert np.linalg.norm(T@P-free*P)<1.e-8
    return T,d,P,free

def extend(T,d,P,depth=3,tol=1.e-10):
    # Each block holds vectors only on the rows having its own doublon count.
    rows=[np.flatnonzero(d==j) for j in np.unique(d)]
    Q=[np.zeros((len(r),0)) for r in rows]
    hop={(a,b):T[u,:][:,v] for a,u in enumerate(rows) for b,v in enumerate(rows) if abs(a-b)<=1}
    levels=[[] for r in rows]
    front=[P[r] for r in rows]
    for step in range(depth+1):
        new=[]
        for j,(q,p) in enumerate(zip(Q,front)):
            for _ in range(2):p=p-q@(q.T@p)
            u,s,_=np.linalg.svd(p,full_matrices=False)
            v=u[:,s>tol*max(1.,s.max(initial=0.))]
            new.append(v)
            Q[j]=np.column_stack([q,v])
            levels[j].extend([step]*v.shape[1])
        if step<depth:
            front=[np.hstack([hop[i,j]@new[j] for j in range(len(rows)) if (i,j) in hop])
                   for i in range(len(rows))]
    for q in Q:assert np.linalg.norm(q.T@q-np.eye(q.shape[1]))<1.e-8
    level=np.concatenate(levels)
    D=np.concatenate([np.full(q.shape[1],j) for j,q in enumerate(Q)])
    A=np.block([[Q[i].T@(hop[i,j]@Q[j]) if (i,j) in hop else
                 np.zeros((Q[i].shape[1],Q[j].shape[1])) for j in range(len(Q))] for i in range(len(Q))])
    assert np.max(abs(A-A.T))<1.e-9
    B=np.zeros((len(d),len(level)))
    for j,r in enumerate(rows):
        B[np.ix_(r,D==j)]=Q[j]
    assert np.linalg.norm(P-B@(B.T@P))<1.e-8
    return (A+A.T)/2,D,level,B

def run(g):
    common=dict(graph=g.label(),sites=g.x*g.y)
    old=curves(g,U_LIST)
    records=[]
    for S in range(g.n+1):
        T,d,P,free=sector(g,S)
        if S==0:e0=free
        A,D,k,B=extend(T,d,P)
        for U in U_LIST:
            ss,_,ek,_,dim=old[U][S]
            assert ss==S and dim==len(d)
            info=dict(**common,U=U,S=S,dim=dim,shell=P.shape[1],free=free,balanced=int(abs(free-e0)<1.e-8),
                      K2=ek)
            for step in range(4):
                m=k<=step
                H=A[np.ix_(m,m)]+np.diag(U*D[m])
                w,c=eigh(H,subset_by_index=(0,0))
                E=w[0]
                psi=B[:,m]@c[:,0]
                residual=np.linalg.norm(T@psi+(U*d-E)*psi)
                assert abs(psi@psi-1.)<1.e-8 and E>=free-1.e-8
                if step:assert E<=info['E'+str(step-1)]+1.e-8
                info.update({f'E{step}':E,f'r{step}':int(m.sum()),f'res{step}':residual})
            # K2 is a nested-determinant Gutzwiller start, contained at depth two.
            assert info['E2']<=ek+1.e-7,(g,S,U,info['E2'],ek)
            records.append(info)
    return records

if __name__=='__main__':
    rows=[]
    for g in graphs():
        v=run(g);rows.extend(v)
        print(g.label(),max(r['r3'] for r in v),flush=True)
        save('block_trials.csv',rows)
