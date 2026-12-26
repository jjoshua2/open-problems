"""An exact ferromagnetic eigenvector and an integer symmetry decomposition of one miss."""
from pathlib import Path
import sys,itertools
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'hubbard-shell-sectors'))
from models import Graph,Model
from analyze import save

def matrices():
    m=Model(Graph(4,3,'PP',3,-.3))
    T=m.T.copy()
    T.data=np.rint(10*T.data).astype(np.int64)
    assert np.max(abs(T.data-10*m.T.data))<1.e-13
    D=m.d.astype(np.int64)
    # Real integer representatives of the six lowest one-electron orbitals.
    x=np.arange(12)%4;y=np.arange(12)//4
    V=np.stack([np.ones(12,int),np.array([1,0,-1,0])[x],np.array([0,1,0,-1])[x],
                 np.array([2,-1,-1])[y],np.array([0,1,-1])[y],(-1)**x],axis=-1)
    assert np.array_equal(np.rint(m.K*10).astype(int)@V,V*np.array([-28,-20,-20,-16,-16,-12]))
    occ=m.occ;n=len(occ)
    pos=np.concatenate([np.repeat(occ,n,axis=0),np.tile(occ,(n,1))],axis=1)
    f=np.rint(np.linalg.det(V[pos])).astype(np.int64)
    f//=np.gcd.reduce(f)
    assert np.any(f) and np.array_equal(T@f,-112*f) and np.all(D*f==0)
    return m,T,D,f

def parts(m,T,D,f):
    n=len(m.occ); dim=n*n
    x=np.arange(12)%4;y=np.arange(12)//4
    maps=[(x+2)%4+4*y,(-x)%4+4*y,x+4*((-y)%3)]
    table={tuple(p):i for i,p in enumerate(m.occ)}
    gen=[]
    for sites in maps:
        dest=sites[m.occ]
        sign=(-1)**sum((dest[:,a]>dest[:,b]).astype(int) for a,b in itertools.combinations(range(3),2))
        to=np.array([table[tuple(p)] for p in np.sort(dest,axis=1)])
        gen.append(((to[:,None]*n+to).ravel(),np.outer(sign,sign).ravel()))
    gen.append((np.arange(dim).reshape(n,n).T.ravel(),np.ones(dim,dtype=int)))
    ident=np.arange(dim)
    for p,s in gen:
        assert np.array_equal(p[p],ident) and np.all(s[p]*s==1)
        assert np.array_equal(D,D[p])
        assert (T[p,:][:,p]!=T.multiply(s[:,None]).multiply(s[None,:])).nnz==0
        for q,r in gen:
            assert np.array_equal(p[q],q[p]) and np.all(s[q]*r==r[p]*s)
    total=0
    for sid,sig in enumerate(itertools.product((1,-1),repeat=4)):
        p=ident[None,:];s=np.ones_like(p)
        for t,(loc,sg) in zip(sig,gen):
            s=np.concatenate([s,t*s*sg[p]],axis=0)
            p=np.concatenate([p,loc[p]],axis=0)
        leader=p.min(0)==ident
        good=np.all((p!=ident)|(s==1),axis=0)
        ids=np.flatnonzero(leader&good)
        keep=p[:,ids]
        _,idx=np.unique(keep.ravel(),return_index=True)
        row=keep.ravel()[idx]
        col=idx%len(ids)
        B=sparse.csr_matrix((s[:,ids].ravel()[idx],(row,col)),shape=(dim,len(ids)),dtype=np.int64)
        W=np.asarray(B.multiply(B).sum(axis=0)).ravel()
        assert np.all(W>=1) and np.all(W<=16)
        M=(B.T@T@B).tocsr()
        assert (M-M.T).nnz==0
        total+=len(ids)
        z=(B.T@f)//W
        if z.any():
            assert np.array_equal(B@z,f)
            assert np.all(D[ids]*z==0) and np.all(M@z==-112*W*z)
        else:assert not (B.T@f).any()
        yield sid,''.join('+' if t==1 else '-' for t in sig),B,ids,M,W,D[ids],z
    assert total==dim

def low(M,W,D,U,k=1):
    h=M.astype(float).multiply((1./np.sqrt(W))[:,None]).multiply((1./np.sqrt(W))[None,:]).tocsr()/10.
    h.setdiag(h.diagonal()+U*D)
    e,r=eigsh(h,k=k,which='SA',v0=np.random.default_rng(182).normal(size=len(W)),tol=1.e-11,ncv=32)
    assert np.linalg.norm(h@r-r*e)<1.e-7
    return e,r/np.sqrt(W[:,None])

def screen():
    m,T,D,f=matrices()
    print('shape',T.shape,'T nnz',T.nnz,'max f',abs(f).max(),'norm2',f@f,flush=True)
    rows=[]
    for sid,sig,B,ids,M,W,d,z in parts(m,T,D,f):
        vals={}
        for u in (3,7,13):
            e,_=low(M,W,d,u,2 if z.any() else 1)
            vals[f'U{u}']=float(e[0])
            if z.any():print('ferro',sig,u,e,flush=True)
        print(sid,sig,len(ids),int(z@z),vals,flush=True)
        rows.append(dict(block=sid,signs=sig,dim=len(ids),ferro=int(z.any()),**vals))
    save('blocks.csv',rows)
if __name__=='__main__':screen()
