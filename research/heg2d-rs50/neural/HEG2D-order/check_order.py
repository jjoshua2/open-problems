# SPDX-License-Identifier: Apache-2.0
"""Independent derivatives and common-grid checks. Run from the regeneration overlay."""
from crystal_order import *
from tensor_order import features,B as widths
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
def logpsi(x,y,a):
    d=lambda u,v:j.sum((j.sin(j.pi*(u[:,None]-v[None,:]))/j.pi)**2,axis=-1)
    p=j.triu(j.ones((26,26)),1)
    amp=j.sum(p*(j.exp(-d(x,x)[...,None]*j.asarray(B))@a[:-1]))
    return amp+sum(j.linalg.slogdet(j.exp(-j.exp(a[-1])*d(x[i:i+13],y[i:i+13])))[1] for i in (0,13))
def field(x):
    b=j.asarray(widths)
    d=x[:,None]-x[None,:]
    d=d-j.rint(d)
    images=j.array([(i,k) for i in range(-1,2) for k in range(-1,2)])
    u,v=j.moveaxis(d[:,:,None,:]+images,-1,0)
    r=(u*u+v*v)[...,None]*b
    w=j.exp(-r)*(1-j.eye(26))[:,:,None,None]*(r<=55)
    a=[w.sum((0,1,2))/2]
    z=(u+1j*v)[...,None]*j.sqrt(b)
    for _ in range(7):
        t=w.sum((1,2))
        a.append((t.real**2+t.imag**2).sum(0))
        w=w*z
    return j.concatenate(a)
def check():
    energy=jax.jit(lambda x,y,a:-scale*(j.trace(jax.hessian(logpsi)(x,y,a).reshape(52,52))+j.sum(jax.grad(logpsi)(x,y,a)**2)))
    grad=jax.jit(jax.jacrev(field))
    for name,s in [('oblique',644813),('square',644814),('relaxed',644815)]:
        a=np.array(json.loads((root/f'{name}.json').read_text())['a'])
        y=sites(name)[0]
        z=np.load(root/f'xtal{s}.npz')
        err=[]
        for i in range(3):
            x=z['x'][i,0]
            E=energy(x,y,a)+1.e6*potential(x)/(26*L)
            F,G=features(x[None])
            h=[abs(float(E)-z['e'][i,0]),abs(np.asarray(field(x))-F[0]).max(),abs(np.asarray(grad(x)).reshape(32,52)-G[0]).max()]
            assert max(h)<1e-7,h
            err.append(h)
        print(name,'max absolute errors in E, F, G',np.max(err,axis=0))
        if s!=644815:
            def estimate(m):
                z=np.load(root/f'proj{s}_{m}.npy')[:,::10 if m==12 else 1]
                return np.average(z[:,:,3],weights=np.exp(z[:,:,2]))
            print('20 minus 12',estimate(20)-estimate(12))
if __name__=='__main__':check()
