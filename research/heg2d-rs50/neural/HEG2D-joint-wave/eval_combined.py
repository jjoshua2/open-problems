# SPDX-License-Identifier: Apache-2.0
"""Exact finite maps. Share Jacobian inversions across arms with identical displacements."""
from fit_combined import *
from replay_triads import pair
def transport(x,u,v,w,pars,steps=12):
    F,G=fields(x,v,select(idx),True)
    b=G@pars[:,:12].T
    p=pars[0,12:]
    assert np.all(pars[:,12:]==p) and abs(p).sum()/steps<.48
    r=u[:,:,None]+b
    log=2*F@pars[:,:12].T
    delta=-(u*u).sum(1)[:,None]-2*(v[:, :,None]*b).sum(1)
    if np.any(p):
        for _ in range(steps):
            g,h,d=orbits(x,v,p/steps)
            A=h[:,0]+np.eye(52)
            sign,l=np.linalg.slogdet(A)
            assert (sign==1).all()
            inv=np.linalg.inv(A)
            r=inv@r
            v=(A@v[...,None])[...,0]
            log+=l[:,None]
            delta-=(inv*d[:,0]).sum((1,2))[:,None]
            x=x+g.reshape(x.shape)
        vc=potential(x)-w
    else:vc=np.zeros(len(x))
    return np.stack([log,1e6*((delta+(r*r).sum(1))/DEN+vc[:,None])],axis=-1)
def piece(args):
    s,i=args
    z=np.load((out if s in new else folder)/f'prep{s}.npz')
    a=[z[k][i:i+1200] for k in ('x','u','v','w')]
    m=dict(np.load(out/'models.npz'))
    def chunk(sl):
        values=[]
        for names in [('previous','separate','conditional'),('amplitude',),('joint',)]:
            values.append(transport(*(r[sl] for r in a),np.stack([m[tag] for tag in names])))
        return np.concatenate(values,axis=1)
    return np.concatenate([chunk(slice(i,i+80)) for i in range(0,len(a[0]),80)])
def run(seeds):
    assert all(((out if s in new else folder)/f"prep{s}.npz").is_file() for s in seeds)
    with ProcessPoolExecutor(6) as pool:
        jobs=[(s,i) for s in seeds for i in range(0,9600,1200)]
        results=pool.map(piece,jobs)
        for s in seeds:
            e=np.load((out if s in new else folder)/f'prep{s}.npz')['e']
            d={'base':np.stack([np.zeros_like(e),e],1).reshape(24,400,2)}
            vals=np.concatenate([next(results) for _ in range(8)])
            vals[:,:,1]+=e[:,None]
            assert np.isfinite(vals).all()
            for j,name in enumerate(['previous','separate','conditional','amplitude','joint']):
                d[name]=vals[:,j].reshape(24,400,2)
            if s not in new:np.testing.assert_allclose(d['previous'],np.load(folder/f'corr{s}.npz')['full'],rtol=0,atol=1e-7)
            np.savez_compressed(out/f'corr{s}.npz',**d)
            print(s,{k:pair(a,d['previous']) for k,a in d.items()},flush=True)
if __name__=='__main__':run(new+valseeds+newseeds)
