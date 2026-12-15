# SPDX-License-Identifier: Apache-2.0
"""Fixed shared steps and control amplitudes. 18 steps are primary, other step counts exploratory."""
from fit_geometry import *
from eval_combined import transport
def unconstrained():
    z=[np.load(f'combined/fit{s}.npz') for s in trainids]
    f,h,c=[np.mean([a[k] for a in z],0) for k in ['forces','h','cov']]
    par=-np.linalg.solve(h+.15*np.diag(h.diagonal())+20*c,f.mean(0))
    assert abs(par[12:]).sum()/18<.48
    return par
counts_test=[9,12,15,18,24]
def colset(n):
    factor=n/12.
    pure=-p/np.sqrt(26.)
    if n==12:return {'joint':amp,'triples':pure}
    return {f'{tag}{n}':vec for tag,vec in [
        ('fixed',amp),('scaled',factor*amp),('increment',amp+(factor-1)*pure),('tied',factor*pure)]}
names=[tag for n in counts_test for tag in colset(n)]+['free18']
def table(x,u,v,e,w):
    f,g=fields(x,v,select(idx),True)
    alphas=np.stack([a for n in counts_test for a in colset(n).values()],axis=1)
    b=g@alphas
    r=u[:,:,None]+b
    l=2*f@alphas
    d=-(u*u).sum(1)[:,None]-2*(b*v[:,:,None]).sum(1)
    z=x.copy()
    start=0
    ans=[]
    for n in range(1,25):
        g,H,D=orbits(z,v,p/12.)
        A=H[:,0]+np.eye(52)
        sign,ld=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=inv@r
        v=(A@v[...,None])[...,0]
        l+=ld[:,None]
        d-=(inv*D[:,0]).sum((1,2))[:,None]
        z=z+g.reshape(z.shape)
        if n in counts_test:
            end=start+len(colset(n))
            vc=potential(z)-w
            E=e[:,None]+1e6*((d[:,start:end]+(r[:,:,start:end]**2).sum(1))/DEN+vc[:,None])
            ans.append(np.stack([l[:,start:end].copy(),E],axis=-1))
            start=end
    return np.concatenate(ans,axis=1)
def piece_depth(arg):
    s,i=arg
    z=np.load(src(s))
    a=[z[k][i:i+1200] for k in ('x','u','v','e','w')]
    free=unconstrained()
    def chunk(sl):
        x,u,v,e,w=[t[sl] for t in a]
        main=table(x,u,v,e,w)
        add=transport(x,u,v,w,free[None],18)
        add[:,0,1]+=e
        return np.concatenate([main,add],1)
    return np.concatenate([chunk(slice(i,i+80)) for i in range(0,1200,80)])
if __name__=='__main__':
    with ProcessPoolExecutor(7) as pool:
        seeds=fresh+archive
        jobs=pool.map(piece_depth,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            a=np.concatenate([next(jobs) for _ in range(8)])
            assert np.isfinite(a).all()
            z={tag:a[:,j].reshape(24,400,2) for j,tag in enumerate(names)}
            if s in archive:
                ref=np.load(f'combined/corr{s}.npz')['joint']
                np.testing.assert_allclose(z['joint'],ref,rtol=0,atol=1e-7)
            np.savez_compressed(results/f'depth{s}.npz',**z)
            print(s,{k:round(pair(x,z['joint'])[0],4) for k,x in z.items()},flush=True)
