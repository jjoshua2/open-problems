"""Lowest state of an open Hubbard-Holstein tile in the displaced (polaron) frame with at most K residual phonons, a subspace of the
full oscillator space. psi(e, m) = sum_p c[e, p] prod_i <m_i| D(-g n_i / w) |p_i>.

    VERIFIER=path/to/verifier python tile.py 8 4 1 5 4        # sites, residual phonons, U, w, g: tile8_4.npz, 2 minutes
    python path/to/verifier/run_pair.py --instance-file chain_32_O_e32_U1_w5_g4.json --state jax:state.py:build --params tile8_4.npz --dir pair
"""
import os,sys,time
sys.path[:0]=[os.environ['VERIFIER']+'/tests',os.environ['VERIFIER']]
import numpy as np, math
from scipy import sparse
from scipy.sparse.linalg import eigsh, LinearOperator
import ed_bosons as ED
L,K,U,w,g=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5])
al=g/w
def disp(a,M):   # <m|D(a)|p>, m,p<=M
    f=math.factorial
    return np.array([[math.exp(-a*a/2)*math.sqrt(f(m)*f(p))*sum((-a)**(p-k)*a**(m-k)/(f(k)*f(m-k)*f(p-k)) for k in range(min(m,p)+1)) for p in range(M+1)] for m in range(M+1)])
ph=ED.compositions(L,K); bonds=[(i,i+1,1) for i in range(L-1)]
occ,_=ED.one_spin(L,L//2,bonds); n1=len(occ)
el=np.array([np.concatenate([d,u]) for d in occ for u in occ]); N=el[:,:L]+el[:,L:]; D=(N==2).sum(1)
diag=(w*ph.sum(1))[None,:]+((U-2*g*g/w)*D-g*g/w*L)[:,None]
# a hop from i to j: displacement of i goes from -al n to -al (n-1). <p'|D(al(n'))D(-al n)|p>: site i D(-al), site j D(+al)
Dm,Dp=disp(-al,K),disp(al,K)
def site_pair(i,j,A,B):
    same=np.ones((len(ph),len(ph)),bool)
    for k in range(L):
        if k not in(i,j): same&=ph[:,k][:,None]==ph[:,k][None]
    return np.where(same,A[ph[:,i][:,None],ph[:,i][None]]*B[ph[:,j][:,None],ph[:,j][None]],0)
def hop1(i,j):    # one spin, directed i -> j
    _,T=ED.one_spin(L,L//2,[(i,j,1)]); T=T.toarray()
    fr=occ[:,i]>occ[:,j]; return np.where(fr[None,:],T,0)
ops=[]
for i in range(L-1):
    for a,b in((i,i+1),(i+1,i)):
        t=sparse.csr_matrix(hop1(a,b)); one=sparse.identity(n1)
        E=(sparse.kron(t,one)+sparse.kron(one,t)).tocsr()
        # row = after the hop. <p'| D(-al n')^+ D(-al n) |p> = D(al(n'-n)): site a n'-n=-1 -> D(-al), site b -> D(+al)
        ops.append((E,sparse.csr_matrix(site_pair(a,b,Dm,Dp))))
shape=diag.shape
def mv(v):
    v=v.reshape(shape); out=diag*v
    for E,S in ops: out+=E@(S@v.T).T
    return out.ravel()
if __name__=="__main__":
    t=time.time(); n=diag.size
    x=np.random.default_rng(0).random((2,n)); a,b=x@np.array([mv(x[0]),mv(x[1])]).T
    assert abs(a[1]-b[0])<1e-7*abs(a[1]), (a,b)
    e,v=eigsh(LinearOperator((n,n),matvec=mv),k=1,which="SA",tol=1e-9,v0=np.ones(n)*np.exp(-diag.ravel()/20))
    print(L,K,n,"E tile",repr(e[0]),"per site",e[0]/L,"%.0fs"%(time.time()-t))
    np.savez(f"tile{L}_{K}.npz",c=v[:,0].reshape(shape),el=el,ph=ph)
