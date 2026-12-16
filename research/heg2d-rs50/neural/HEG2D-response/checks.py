# SPDX-License-Identifier: Apache-2.0
"""Independent energy and wavefunction checks against the JAX representation."""
import json
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from pathlib import Path
import numpy as np
from generate import fields,features
from sample26 import src,b
from state import neural_base,wrap,adapter
from check_units import check as plain_energy

def instance(rs):
    return dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=rs,twist='Gamma'))

def energy(rs,strength):
    r=np.load(f'archive/n{rs}.npz')
    x=r['probes'][:4,0,:52].copy()
    p={k:j.asarray(v) for k,v in np.load(src).items()}
    model=neural_base(instance(rs),strength)
    L=rs*np.sqrt(26*np.pi)
    def check(z):
        log=lambda v:model(p,v[None])[1][0]
        g=jax.grad(log)(z)
        return g*L,-.5*(j.trace(jax.hessian(log)(z))+g@g)/26
    results=jax.jit(check)
    d=strength-.5
    for i,z in enumerate(x):
        g,t=results(z*L)
        grad=r['grad'][i,0]
        a=r['a'][i,0]
        E=1e6*(float(t)+b.potential(z.reshape(26,2))/(26*L))
        np.testing.assert_allclose(E,a[0]+d*a[2]+d*d*a[3],atol=1.e-6,rtol=0)
        np.testing.assert_allclose(g,grad[:52]+d*grad[52:],atol=1.e-8,rtol=0)
    print('energy OK',rs,strength,flush=True)
    jax.clear_caches()

def test(label,duration=1.,coeff=None):
    if label.startswith('n'):
        rs=int(label[1:3]); strength=float(label[4:]);n=26
        inst=instance(rs)
        base=neural_base(inst,strength)
        p=dict(np.load(src))
        r=np.load(f'archive/n{rs}.npz')
        x=r['probes'][:4,0,:52].copy().reshape(4,n,2)
        g=r['grad'][:4,0]
        u=(g[:,:52]+(strength-.5)*g[:,52:]).copy()
        data='neural.json'
    else:
        n=int(label.split('_')[0]);rs=5
        inst=json.loads(Path('instances',label+'.json').read_text())
        base=adapter(True).build(inst)
        p=dict(np.load(f'models/{label}/params.npz'))
        pt=np.load('archive/'+label+'.npz')['point']
        x=pt[:,2:2+2*n].copy().reshape(4,n,2)
        u=pt[:,2+2*n:].copy()
        data='plain.json'
    if coeff is None:coeff=json.loads(Path(data).read_text())[label]['coefficients']
    a=np.array(coeff)*duration
    L=rs*np.sqrt(np.pi*n)
    model=wrap(inst,base,coeff,duration)
    F,G=features(x,L,rs)
    ix=[0,1,6,7]
    val=F[:,ix]@a
    grad=u+G[:,:,ix]@a
    sign,log=base(p,x.reshape(-1,2*n)*L)
    y=x.copy()
    for _ in range(int(8*duration)):
        _,_,v,H,_=fields(y,u,n/26)
        grad=np.linalg.solve(np.eye(2*n)+H/8,grad[...,None])[...,0]
        y+=v.reshape(y.shape)/8
    perm=y.copy()
    perm[:,[0,1]]=perm[:,[1,0]]
    batch=np.vstack([y,perm,(y+.296)%1]).reshape(-1,n*2)
    s,l=jax.jit(model)(p,batch*L)
    np.testing.assert_array_equal(s,np.r_[sign,-sign,sign])
    e=float(abs(l.reshape(3,-1)-log-val).max())
    h=jax.jit(jax.grad(lambda z:model(p,z[None]*L)[1][0]))(y[0].ravel())
    err=float(abs(h-grad[0]).max())
    print(label,duration,e,err,flush=True)
    assert e<1.e-8 and err<1.e-6
    jax.clear_caches()

if __name__=='__main__':
    for s in ['21_P_21_0_5','26_P_13_13_5']:plain_energy(s)
    for rs,s in [(30,.5),(40,1.),(50,0.)]:energy(rs,s)
    for label in ['n30_0.5','n40_1.0','n50_1.0','26_P_13_13_5']:test(label)
