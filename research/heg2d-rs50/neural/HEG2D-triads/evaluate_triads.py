# SPDX-License-Identifier: Apache-2.0
from triads import *
from jacobian_grad import log_grad
from scipy.sparse import csr_matrix
def transform(y,mode,params):
    K,signs,(a,b,c),starts,sizes=mode
    phase=np.exp(1j*(K@y.transpose(0,2,1)))*signs
    rho=np.column_stack([phase.sum(-1),np.ones(len(y))])
    u,v,w=[rho[:,i] for i in [a,b,c]]
    weights=np.repeat(params/sizes[:,None],sizes,axis=0)
    f=(u*v*w).real@weights
    m=len(K)+1
    K0=np.vstack([K,[0,0]])
    lap=-(u*v*w).real*((K0[a]**2+K0[b]**2+K0[c]**2).sum(1))
    grad=np.zeros((len(y),52,len(params.T)))
    chunks=[]
    for col,i,j,t,h in [(a,b,c,v*w,u),(b,c,a,w*u,v),(c,a,b,u*v,w)]:
        lap-=2*(K0[i]*K0[j]).sum(1)*(abs(h)**2)*np.where(col<0,1.,1./np.sqrt(N))
        chunks.append(t)
    cat=np.concatenate(chunks,axis=1)
    index=np.concatenate([a,b,c])%m
    for j in range(params.shape[1]):
        B=csr_matrix((np.tile(weights[:,j],3),(index,np.arange(len(index)))),shape=(m,len(index)))
        coeff=(B@cat.T)[:-1].T
        grad[:,:,j]=-((coeff[:,:,None]*phase).imag.transpose(0,2,1)@K).reshape(-1,52)
    return f,grad,lap@weights
def run(seed,modelpath='models.npz',folder='cache',local=False):
    y,e,l,z=info(seed)
    models=dict(np.load(modelpath))
    par=np.stack(list(models.values()),axis=1)
    active=np.flatnonzero(np.any(par!=0,axis=1))
    mode=select(active)
    if local:
        _,_,g,d=data(seed)
    def chunk(sl):
        x=y[sl]
        f,grad,lap=transform(x,mode,par[active])
        A=matrix(x,P[8:])
        inv=np.linalg.inv(A)
        r=inv@grad
        corr=2*np.einsum('nij,ni->nj',grad,z[sl])+(r*r).sum(1)
        vals=[l[sl,None]+2*f,e[sl,None]+corr*(1e6/DEN)]
        if local:
            _,_,h=refit(x,g[sl],d+P[:8])
            dj=np.einsum('nij,ni->nj',grad,log_grad(x,P[8:],inv))
            if sl.start==0:
                orig=np.stack([direction(x,P[8:],v) for v in grad.transpose(2,0,1)],axis=1)
                np.testing.assert_allclose(dj,orig,atol=5.e-7,rtol=1e-7)
            diff=lap+2*np.einsum('nij,ni->nj',grad,h)+2*(grad*grad).sum(1)+dj
            vals.append(vals[1]-diff*(1e6/DEN))
        return np.stack(vals,-1)
    out=np.concatenate([chunk(slice(i,i+96)) for i in range(0,len(y),96)])
    assert np.isfinite(out).all()
    np.savez_compressed(f'{folder}/v{seed}.npz',joint=np.stack([l,e,e],-1)[:,:out.shape[-1]].reshape(24,400,-1),
                        **{k:out[:,j].reshape(24,400,-1) for j,k in enumerate(models)})
def check():
    y,e,l,z=info(train[0]);y=y[:2]; z=z[:2]
    params=np.stack(list(dict(np.load('models.npz')).values()),axis=1)
    mode=select(range(len(keys)))
    f,g,lap=transform(y,mode,params)
    fv,d=fields(y,z,mode,True)
    np.testing.assert_allclose(f,fv@params,atol=1e-12)
    np.testing.assert_allclose(g,d@params,atol=1e-12)
    h=1.e-4
    delta=np.eye(52).reshape(1,52,N,2)*h
    def val(t):
        x=(y[:,None]+t*delta).reshape(-1,N,2)
        return transform(x,mode,params)[0].reshape(2,52,-1)
    a,b,c,d=[val(i) for i in [1,-1,2,-2]]
    gd=(8*(a-b)-c+d)/(12*h)
    ld=(16*(a+b)-c-d-30*f[:,None]).sum(1)/(12*h*h)
    print('grad,lap errors',abs(gd-g).max(),abs(ld-lap).max())
    np.testing.assert_allclose(gd,g,atol=1e-8,rtol=0)
    np.testing.assert_allclose(ld,lap,atol=2e-5,rtol=0)
    for x in [y[:,::-1],y[:,::-1,::-1],(y+[.22,-.78])%1,y*[-1,1],y[:,np.r_[1,0,2:26]]]:
        np.testing.assert_allclose(transform(x,mode,params)[0],f,atol=1e-12)
if __name__=='__main__':
    check()
    if len(sys.argv)>1:
        seeds={'valid':valid,'test':test,'train':train}[sys.argv[1]]
        with ProcessPoolExecutor(5) as pool:
            args=[pool.submit(run,s,local='local' in sys.argv) for s in seeds]
            for a in args: a.result()
