"""Ritz spaces from ordered changes in double occupancy. Rightmost letter acts first."""
import numpy as np
import scipy.linalg as la
from controls import krylov
from models import normalized
op={'+':1,'0':0,'-':-1}
extra=['+', '-', 'D+', 'D-', '++', '+-', '-+', '--', '0+', '0-', '+0', '-0']
base=['I','D','T','DD','DT','TD','TT']
resolved=['I','D','0','+','-','DD','D0','D+','D-']+[a+b for a in op for b in op]
def path_vectors(m,p):
    d,T=m.d,m.T
    B={'I':p,'D':d*p,'T':T@p}
    for a,j in op.items():
        B[a]=m.splits[j]@p
    for a in ['T','D']:
        for b in ['T','D']:
            B[a+b]=d*B[b] if a=='D' else T@B[b]
    for b in op:
        B['D'+b]=d*B[b]
        for a,j in op.items():
            B[a+b]=m.splits[j]@B[b]
    return B

def spectrum(G,A,tol=1.e-11,coeff=False):
    # Normalize and whiten the Gram matrix. Drop numerically null combinations.
    r=1./np.sqrt(np.maximum(np.diag(G),1.e-24))
    w,L=la.eigh(r[:,None]*G*r[None,:])
    use=w>tol*w[-1]
    M=r[:,None]*L[:,use]/np.sqrt(w[use])
    h=M.T@A@M
    val,u=la.eigh((h+h.T)*.5)
    return (val[0],M@u[:,0]) if coeff else (val[0],len(val))
def project(H,B):
    G=B.T@B
    HB=H@B
    A=B.T@HB
    return G,(A+A.T)*.5,HB.T@HB

def subset(names,keys,G,A,HH):
    i=np.array([keys.index(a) for a in names])
    ix=np.ix_(i,i)
    e,c=spectrum(G[ix],A[ix],coeff=True)
    var=c@HH[ix]@c-e*e
    return e,max(0.,var)

def endpoint(H,d,B):
    """Project paths onto each final doublon number. Compute in sparse form."""
    import scipy.sparse as sp
    n=int(d.max())+1
    by_d=sp.csr_matrix((np.ones(len(d)),(np.arange(len(d)),d.astype(int))),shape=(len(d),n))
    X=sp.hstack([by_d.multiply(v[:,None]) for v in B],format='csr')
    G=(X.T@X).toarray()
    A=(X.T@(H@X)).toarray()
    # Filter negligible vectors from accidental symmetry cancellations.
    valid=np.diag(G)>1.e-20
    return spectrum(G[np.ix_(valid,valid)],A[np.ix_(valid,valid)])

def benchmark(m,H,p,save=None,full=True):
    B=path_vectors(m,p)
    Q=krylov(H,p,6)
    ham=Q.T@(H@Q)
    out={}
    for k in range(1,7):
        r=ham[:k+1,:k+1]
        e,c=la.eigh((r+r.T)*.5)
        v=Q[:,:k+1]@c[:,0]
        y=H@v-e[0]*v
        out['K'+str(k)]=e[0]
        out['K'+str(k)+'_var']=y@y
    keys=list(B)
    X=np.stack(list(B.values()),axis=1)
    G,A,HH=project(H,X)
    del X
    if save is not None: np.savez_compressed(save,G=G,A=A,HH=HH,keys=keys)
    groups={'split1':base[:3], 'split2':base, 'path1':resolved[:5],
            'path2':resolved,'first_plus':resolved[:9],'split2_pm':base+['+','-'],
            'split2_loop':base+['+-','-+'],'pm_no_order':base+['++','--','+-','-+'],
            'path2_noDD':[a for a in resolved if a!='DD']}
    for name,seq in groups.items():
        e,var=subset(seq,keys,G,A,HH)
        out[name]=e;out[name+'_var']=var
    if full:
        for k in (1,2):
            seq=['I',*op]+([a+b for a in op for b in op] if k==2 else [])
            out['end'+str(k)],out['end'+str(k)+'_rank']=endpoint(H,m.d,[B[a] for a in seq])
    for higher,lower in (('path2','split2'),('split2','K2'),('path1','split1'),('path2','path1'),('end1','path1'),('end2','path2')):
        if higher in out: assert out[higher]<out[lower]+5e-8,(higher,lower,out[higher]-out[lower])
    return out
