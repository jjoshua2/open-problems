"""Free closed-shell spin labels conditional on the seven positions and an empty disk."""
from cage import a,o,p,compute_stats,pack,loadcoords,root
import sys,json,numpy as np
from scipy.special import j1
def kernel(x,L,n):
    u=n//2
    t=np.mgrid[-6:7,-6:7].reshape(2,-1).T
    m=(t*t).sum(1);idx=m.argsort()
    assert m[idx[u-1]]<m[idx[u]]
    k=t[idx[:u]]*2*np.pi/L
    R=np.linalg.norm(x,axis=-1).max(1)
    assert R.max()<L/2
    z=R[:,None,None]*np.linalg.norm(k[:,None]-k[None,:],axis=2)
    disk=(np.pi*(R/L)**2)[:,None,None]*np.divide(2*j1(z),z,out=np.ones_like(z),where=z!=0)
    U=np.exp(1j*x@k.T)/L
    B=np.eye(u)-disk
    A=U@np.linalg.solve(B,U.conj().transpose(0,2,1))
    assert abs(A.imag).max()<1e-7
    return A.real
def probabilities(K):
    z=np.arange(64);m=np.column_stack([np.ones(64,dtype=int),(z[:,None]>>np.arange(6))&1])
    # Block determinant, zero all interspecies entries.
    mask=(m[:,:,None]==m[:,None,:])
    t=np.linalg.det(K[:,None]*mask)
    assert t.min()>-1e-9
    return t/t.sum(1,keepdims=True)
def process(tag):
    y=loadcoords(tag);n=(y.shape[2]-7)//2;L=np.sqrt(n*np.pi)
    xs=y[:,:,7:].reshape(*y.shape[:2],n,2)
    P=[];err=0
    rng=np.random.default_rng(23100+n)
    for c in xs:
        a=c[np.arange(384)*len(c)//384]
        d=a-a[np.arange(len(a)),rng.integers(n,size=len(a)),:][:,None,:]
        d-=L*np.rint(d/L)
        i=np.argsort((d*d).sum(2),axis=1)[:,:7]
        t=d[np.arange(len(a))[:,None],i]
        o=np.arctan2(t[:,1:,1],t[:,1:,0]).argsort(1)
        t[:,1:]=t[np.arange(len(t))[:,None],o+1]
        K=kernel(t,L,n);probs=probabilities(K)
        P.append(probs.mean(0))
        sel=[0,1,2];other=[3,4,5,6]
        err=max(err,abs(np.linalg.det(K[0][np.ix_(sel,sel)])*np.linalg.det(K[0][np.ix_(other,other)])/np.linalg.det(K[0])-probs[0,3]/probs[0,63]))
    P=np.array(P);T=P.sum(0)
    f=np.vstack([T,T-P])
    stats=pack(compute_stats(f))
    for num,col in [(2,'straight2'),(4,'straight4')]:
        if num==4:continue
        z=f[:,(p==num)&(o_global==1)].sum(1)/f[:,p==num].sum(1)
        stats.update(pack({col:z}))
    print(tag,[(k,np.round(stats[k],4)) for k in ['straight2','straight4','straight4_delta','x','y','x4','y4']],flush=True)
    (root/('exchange'+tag+'.json')).write_text(json.dumps(dict(results=stats,means=P.mean(0).tolist(),err=err),indent=1))
o_global=o
if __name__=='__main__':
    for tag in sys.argv[1:]:process(tag)
