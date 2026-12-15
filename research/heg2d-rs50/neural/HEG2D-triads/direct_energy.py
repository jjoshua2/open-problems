# SPDX-License-Identifier: Apache-2.0
from evaluate_triads import *
seeds=[642817,642819,642818,642820]
def direct(s):
    a=np.load(f'direct/{s}.npz')['a'].reshape(-1,106)
    models=dict(np.load('models.npz'))
    par=np.stack(list(models.values()),axis=1)
    mode=select(range(len(keys)))
    def chunk(sl):
        e0,lw,x,g=a[sl,0],a[sl,1],a[sl,2:54].reshape(-1,N,2),a[sl,54:]
        l,e,z=process(x,g,np.zeros(8),e0)
        f,grad,lap=transform(x,mode,par)
        inv=np.linalg.inv(matrix(x,P[8:]))
        r=inv@grad
        corr=2*np.einsum('nij,ni->nj',grad,z)+(r*r).sum(1)
        _,_,h=refit(x,g,P[:8])
        dj=np.einsum('nij,ni->nj',grad,log_grad(x,P[8:],inv))
        diff=lap+2*np.einsum('nij,ni->nj',grad,h)+2*(grad*grad).sum(1)+dj
        w=l[:,None]+2*f-lw[:,None]
        np.testing.assert_allclose(w[:,list(models).index('all')],0.,atol=1e-11)
        vals=np.stack([w,e[:,None]+corr*(1e6/DEN),e[:,None]+(corr-diff)*(1e6/DEN)],-1)
        return np.concatenate([np.stack([l-lw,e,e],-1)[:,None],vals],axis=1)
    out=np.concatenate([chunk(slice(i,i+96)) for i in range(0,len(a),96)])
    assert np.isfinite(out).all()
    np.savez_compressed(f'direct/v{s}.npz',**{k:out[:,j].reshape(24,400,-1) for j,k in enumerate(['joint']+list(models))})
    print('processed',s,flush=True)
if __name__=='__main__':
    import time
    with ProcessPoolExecutor(3) as pool:
        pending=[]
        for s in sorted(seeds):
            p=Path(f'direct/{s}.npz')
            while not p.exists():
                time.sleep(2)
            time.sleep(1)
            pending.append(pool.submit(direct,s))
        for r in pending:r.result()
