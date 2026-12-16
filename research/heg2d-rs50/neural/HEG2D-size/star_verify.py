# SPDX-License-Identifier: Apache-2.0
"""Check the divergence identity against rebuilding the destination mixed estimator directly."""
from star_new import *
def verify_bridge(name,dest):
    suffix='' if dest==14 else 'to'+str(dest)
    n,tri,r,z=fetch(name)
    x=z['data'][:,0,:2*n].copy().reshape(-1,n,2)
    L=dest*np.sqrt(n*np.pi)
    fn=state(n,tri,dest)
    def jet(v):
        log=lambda w:fn(w)[1]
        g=jax.grad(log)(v)
        return log(v),g,-(j.trace(jax.hessian(log)(v))+g@g)/(2*n*L**2)
    log,u,t=map(np.asarray,jax.jit(jax.vmap(jet))(x.reshape(len(x),-1)))
    shift=2*(log-z['data'][:,0,-1])
    e=1e6*(t+ewald(x,tri)/(n*L))
    f,pairs=group(n,tri,dest,x,u,e,[4,8])
    choices=vectors(n,tri,dest,[4,8])
    a=np.load(root/(name+suffix+'_bridge.npz'))['z'][-1,:, :,0].copy()
    a[:,:,1]+=np.load(root/(name+suffix+'_stein.npz'))['control'][:,:,0]
    errors=[]
    for idx,k in enumerate(corners):
        m,b=choices[k]
        Z,l,h,v=pairs[m//4-1]
        q=cost(Z,f,l,h,b)
        q[:,0]+=shift
        errors.append(abs(q-a[idx]).max(0))
    err=np.max(errors,axis=0)
    p=stress(name,choices,dest)
    print(name,dest,err,max(p.values()),flush=True)
    assert err.max()<1.e-6
    return dict(error=err,pressure=p)
if __name__=='__main__':
    a={}
    for name,r in [('s30',14),('t30',14),('s30',22),('t30',22),('s30',42)]:
        a[name+'to'+str(r)]=verify_bridge(name,r)
        jax.clear_caches()
    save(root/'validation.json',a)
