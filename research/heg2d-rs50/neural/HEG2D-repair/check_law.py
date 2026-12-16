# SPDX-License-Identifier: Apache-2.0
"""Check the output-space state against independent preimage values and derivatives."""
import json
from generate import features,fields,dims
from law import terms
import numpy as np
import jax
jax.config.update('jax_enable_x64',True)
from state_reciprocal import adapter,wrap
from pathlib import Path

def test(label,spin):
    n,rs,L=dims(label)
    instance=json.loads(Path(f'instances/{label}.json').read_text())
    params=dict(np.load(f'models/{label}/params.npz'))
    base=adapter(True).build(instance)
    apply,_=wrap(instance,base,spin)
    pt=np.load('archive/'+label+'.npz')['point']
    x=pt[:,2:2+2*n].copy().reshape(-1,n,2)
    initial=pt[:,2+2*n:].copy()
    F,G=features(x,L,rs)
    a=terms(label)['spin' if spin else 'reciprocal']
    val=F@a
    grad=initial+G@a
    sign,log=base(params,x.reshape(-1,2*n)*L)
    y=x.copy()
    for _ in range(8):
        _,_,g,H,_=fields(y,initial,n/26)
        grad=np.linalg.solve(np.eye(2*n)+H/8,grad[...,None])[...,0]
        y+=g.reshape(x.shape)/8
    perm=y.copy()
    perm[:,[0,1]]=perm[:,[1,0]]
    batch=np.vstack([y,perm,(y+.296)%1]).reshape(-1,n*2)
    s,l=jax.jit(apply)(params,batch*L)
    np.testing.assert_array_equal(s,np.r_[sign,-sign,sign])
    e=float(abs(l.reshape(3,-1)-log-val).max())
    g=jax.jit(jax.grad(lambda z:apply(params,z[None]*L)[1][0]))(y[0].ravel())
    h=float(abs(g-grad[0]).max())
    print(label,e,h,flush=True)
    assert e<1.e-8 and h<1.e-6
    jax.clear_caches()
    return dict(log_error=e,gradient_error=h)
if __name__=='__main__':
    test('37_P_37_0_10',False)
    test('42_P_21_21_20',False)
    test('42_P_21_21_10',True)
