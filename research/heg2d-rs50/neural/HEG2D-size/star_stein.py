# SPDX-License-Identifier: Apache-2.0
"""Recenter the mixed kinetic estimator at destination density with a zero-integral score."""
from star_density import *
def batch(n,tri,r,x,u,dest):
    t=dest/r
    L=dest*np.sqrt(np.pi*n)
    s=1e6/(2*n*L**2)
    f,g=features(x,n,tri,r)
    d=f[:,10:12]@np.array([np.sqrt(t)-1,t-np.sqrt(t)])
    v=g[:,:,10:12]@np.array([np.sqrt(t)-1,t-np.sqrt(t)])
    # Independent trace in Cartesian coordinates. Only the undifferentiated base
    # determinant cancels, so this Hessian never needs its inverse.
    fn=lap(n,tri,r,dest)
    a,b,laplacian=map(np.asarray,fn(x))
    np.testing.assert_allclose(a,d,rtol=0,atol=1.e-9)
    np.testing.assert_allclose(b,v,rtol=0,atol=1.e-8)
    tau=tau50*(dest/50)**1.5
    p=-tau/L*ewald(x,tri,soft=L/(4*np.sqrt(tau)))[1]
    amp=spectral[0]*p+np.sqrt(t)*(g[:,:,1:4]@spectral[1:])
    fixed=laplacian+2*dot(u+v,v)
    slope=2*dot(amp,v)
    # Propagate v to evaluate v dot grad(log det J) for the full composed map.
    y=x.copy()
    div=np.zeros(len(x))
    out={}
    for m in range(1,9):
        D,H,T=tensor(n,tri)(y,v)
        J=np.eye(2*n)+H/8
        div+=np.einsum('nij,nij->n',np.linalg.inv(J),T)/8
        v=mul(J,v)
        y+=D.reshape(y.shape)/8
        if m in (4,8):
            for i in (4,8):out[f's{m}_{i}']=-s*(fixed+div+i/8*slope)
    return np.stack([out[k] for k in corners])
@lru_cache(None)
def lap(n,tri,r,dest):
    A,R,images,cut,u,eta,p,K,G=config(n,tri,r)
    a,_,b,*_=shape(n,tri,dest)
    ii,jj=np.triu_indices(n,1)
    def diff(y):
        x=y.reshape(n,2)
        d=x[ii]-x[jj]
        z=(d-j.round(d@R)@A)[:,None,:]+images
        t=j.minimum(j.linalg.norm(z,axis=2)/cut,1.)
        val=0.
        for w in (a-u)[::-1]:val=val*t+w
        ph=x@G.T
        return (val*(t-1)**3).sum()+(j.sin(ph).sum(0)**2+j.cos(ph).sum(0)**2-n)@(b-p)
    def one(x):
        v=x.ravel()
        return diff(v),jax.grad(diff)(v),j.trace(jax.hessian(diff)(v))
    return jax.jit(jax.vmap(one))
def generate_stein(name,dest,suffix=''):
    n,tri,r,z=fetch(name)
    x=z['data'][:,:,:2*n].copy().reshape(-1,n,2)
    u=np.load(root/(name+'_energy.npz'))['g']
    control=np.hstack([batch(n,tri,r,x[i:i+32],u[i:i+32],dest) for i in range(0,len(x),32)]).reshape(4,24,80)
    # Check log weights at source coordinates against independently evaluated destination logs.
    raw=np.load(root/(name+suffix+'_bridge.npz'))['z'][-1]
    idx=np.arange(0,len(x),80)
    y=x[idx]
    val=np.array([logval(a,config(n,tri,dest))[1] for a in y])-z['data'][:,0,-1]
    f=features(y,n,tri,dest)[0]
    for m in (4,8):
        j=m//4-1
        ld=np.load(root/(name+'_arms.npz'))[corners[j]][:,0,0]-features(y,n,tri,r)[0][:,:4]@spectral
        np.testing.assert_allclose(raw[j,:,0,0],ld+2*val+f[:,:4]@spectral,atol=1.e-9,rtol=0)
    np.savez_compressed(root/(name+suffix+'_stein.npz'),control=control)
def score_stein(name,suffix=''):
    q=np.load(root/(name+suffix+'_bridge.npz'))['z'][-1].copy()
    q[:,:,:,1]+=np.load(root/(name+suffix+'_stein.npz'))['control']
    ok=safety(name)['ok']
    gains={k:compare(q,{i:d for i,d in enumerate(c) if d},ok) for k,c in zip(labels,mat)}
    for k,d in gains.items():print(name,k,np.round(d['value'],3),d['admit'],flush=True)
    return dict(arms={k:describe(a) for k,a in zip(corners,q)},gains=gains)
if __name__=='__main__':
    for name in read('first'):
        generate_stein(name,14)
        save(root/(name+'_stein.json'),score_stein(name))
