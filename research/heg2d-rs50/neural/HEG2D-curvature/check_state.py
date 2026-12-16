# SPDX-License-Identifier: Apache-2.0
"""Check the output-space state against independent preimage values and derivatives."""
import json
from extract import terms,fields,mul,T,dims
import numpy as np
import jax
jax.config.update('jax_enable_x64',True)
from state_curvature import adapter,wrap
from pathlib import Path

def test(label,mixing):
    n,rs,L=dims(label)
    up=int(label.split('_')[2])
    instance=json.loads((T/f'instances/HEG2D_square_{label}.json').read_text())
    params=dict(np.load(T/f'states/square_{label}/params.npz'))
    base=adapter()._base('state_ext_nj.py' if 'nn_w' in params else 'state_ext_lean.py',instance)
    apply,_=wrap(instance,base,mixing)
    d=np.load('fixtures/'+label+'.npz')
    x=d['x'].copy()
    initial=d['u'].copy()
    F,G=terms(x,up,rs,L,1.)
    a=np.zeros(13)
    a[[0,1,6]]=1+mixing,1-mixing,6*mixing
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
    print(label,mixing,e,h,flush=True)
    assert e<1.e-8 and h<1.e-6
    jax.clear_caches()
    return dict(mixing=mixing,log_error=e,gradient_error=h)
if __name__=='__main__':
    tests=[('37_P_37_0_40',.7101342032039146),('37_P_37_0_75',1.),('42_P_21_21_50',1.)]
    results={k:test(k,v) for k,v in tests}
    print(json.dumps(results))
