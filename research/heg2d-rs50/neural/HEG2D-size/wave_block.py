# SPDX-License-Identifier: Apache-2.0
"""Local strain preconditioner with an exact center-of-mass completion."""
from wave_volume import cv2,step
from wave_flow import *
from base import save
import wave_volume as vol

def mul(a,x):return (a@x.reshape(-1,2,1)).reshape(x.shape)
def center(x):
    v=x.reshape(-1,2)
    return (v-v.mean(axis=0)).reshape(x.shape)

def prepare(block):
    n=len(block)
    D=np.eye(2)+n/(n-1)*block
    L=np.linalg.cholesky(D)
    K=np.linalg.inv(L)
    G=K.transpose(0,2,1)@K
    S=D.mean(0)
    # W=L^T U chol(S)^(-T). W^T W=I, W spans the whitened translations.
    W=L.transpose(0,2,1).reshape(2*n,2)@np.linalg.inv(np.linalg.cholesky(S)).T/np.sqrt(n)
    offset=np.linalg.slogdet(D)[1].sum()-np.linalg.slogdet(S)[1]
    return K,G,W,offset

def block_step(op,x,v,z,w):
    n=len(x)
    eps=1.e-16
    d,h,b=op.evaluate(x+1j*eps*v.reshape(x.shape),blocks=True)
    K,G,W,offset=prepare(b.real/8)
    B=b.imag/(8*eps)
    X=lambda a:h(a).real/8
    Y=lambda a:h(a).imag/(8*eps)
    J=LinearOperator((2*n,)*2,matvec=lambda a:a+X(a),dtype=float)
    def whiten(a):
        u=mul(K.transpose(0,2,1),a)
        return mul(K,center(J@center(u)))+W@(W.T@a)
    T=LinearOperator(J.shape,matvec=whiten,dtype=float)
    def solve(op,a):
        y,info=cg(op,a,rtol=1.e-13,maxiter=200)
        if info:raise ArithmeticError('solve failed')
        return y
    u=s=z.copy()
    for j in range(1,81):
        u=(T@u-u)/j
        s=s+u
        if np.linalg.norm(u)<1.e-16*np.linalg.norm(z):break
    else:raise ArithmeticError('exp action failed')
    a=solve(T,s)
    logw=offset+.5*((z-a)@(z+a))
    w=center(w)
    slope=np.einsum('ijk,ikj->',G,B)+(solve(J,w)-mul(G,w))@Y(w)
    return x+d.real/8,v+X(v),logw,slope

def dense(A,Y,z,w):
    n=len(A)//2
    U=np.tile(np.eye(2),(n,1))/np.sqrt(n)
    Q=U@U.T
    P=np.eye(2*n)-Q
    ix=np.arange(n)
    blocks=lambda v:v.reshape(n,2,n,2)[ix,:,ix,:]
    K,G,W,offset=prepare(blocks(A)-np.eye(2))
    def diag(b):return (np.eye(n)[:,None,:,None]*b[:,:,None,:]).reshape(2*n,2*n)
    C=diag(K)
    T=C@(A-Q)@C.T+W@W.T
    l,V=np.linalg.eigh(T)
    assert min(l)>0
    assert abs(np.trace(T)-2*n)<1.e-10
    np.testing.assert_allclose(np.log(l).sum()+offset,np.linalg.slogdet(A)[1],rtol=0,atol=1e-10)
    f=np.log(l)-(l-1)
    g=offset+.5*((1-np.exp(-2*f))@(V.T@z)**2)
    ctrl=diag(G)
    R=P@(np.linalg.inv(A)-ctrl)@Y@P
    e=np.trace(ctrl@Y)+w@R@w
    np.testing.assert_allclose(np.trace(ctrl@Y)+np.trace(R),np.trace(np.linalg.solve(A,Y)),atol=1.e-8,rtol=0)
    return g,e,cv2(f),.5*np.sum((R+R.T)**2),max(abs(l-1))

def test(name):
    k=wf.keys[name]
    n,r,up,L=box(k)
    op=Flow(n)
    raw=np.load(Path(wf.folder,k+'.npz'))['rows'][:8,0]
    x,v=positions(raw,n)
    x=np.concatenate([x,.5+.08*(x[:1]-.5)])
    v=np.concatenate([v,v[:1]])
    rng=np.random.default_rng(3698+n)
    out=[]
    for i,(a,g) in enumerate(zip(x,v)):
        y=a.copy()
        q=g.copy()
        s=t=rad=0.
        err=np.zeros(2)
        for j in range(8):
            D,H,T=fields(a[None],g[None],n/26)[2:5]
            A=np.eye(2*n)+H[0]/8
            z,w=rng.normal(size=(2,2*n))
            l,e,c,d,h=dense(A,T[0]/8,z,w)
            s+=c
            t+=d
            rad=max(h,rad)
            if i in (0,1,8):
                y,q,l0,e0=block_step(op,y,q,z,w)
                err=np.maximum(err,abs(np.array([l0-l,e0-e])))
            a=a+D.reshape(a.shape)/8
            g=A@g
        rec=dict(cv=np.sqrt(np.expm1(s)),slope_se=1.e6/(2*n*L**2)*np.sqrt(t),radius=rad)
        if i in (0,1,8):
            rec['errors']=err
            assert max(err)<1.e-5,err
        out.append(rec)
    print(name,np.median([[d['cv'],d['slope_se'],d['radius']] for d in out[:8]],0),out[-1],flush=True)
    return out
if __name__=='__main__':save('block_results.json',{name:test(name) for name in wf.keys})
