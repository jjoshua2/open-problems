# SPDX-License-Identifier: Apache-2.0
"""Independent directional second derivatives of the signed amplitude, no log subtraction."""
from pathlib import Path
import importlib.util
import json
import sys
import numpy as np
import jax
import jax.numpy as jnp

jax.config.update('jax_enable_x64',True)
assert jax.default_backend()=='cpu'
out=Path('window21/data')
key=sys.argv[2]
spec=importlib.util.spec_from_file_location('frozen',sys.argv[1])
module=importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
f=module.build(json.loads((out/'instance30.json').read_text()))
with np.load(out/(key+'.npz'),allow_pickle=False) as a:
    weights={k:jnp.asarray(a[k]) for k in a}


@jax.jit
def evaluate(x):
    s,y=f(weights,x[None])
    def ratio(v):
        a,b=f(weights,v[None])
        return s[0]*a[0]*jnp.exp(b[0]-y[0])
    def along(e):
        def d(v):
            return jax.jvp(ratio,(v,),(e,))[1]
        return jax.jvp(d,(x,),(e,))
    g,t=jax.lax.map(along,jnp.eye(x.size,dtype=x.dtype))
    return s[0],y[0],g,-5.e5/21*t.sum(),5.e5/21*jnp.square(g).sum()


with np.load(out/(key+'ref.npz'),allow_pickle=False) as a:
    v=[evaluate(x) for x in a['x']]
    h,l,g,t,q=[np.asarray(r) for r in zip(*v)]
    assert t.dtype==g.dtype==np.float64
    np.testing.assert_array_equal(h,np.where(a['logpsi'].imag!=0,-1,1))
    result=dict(T=t.tolist(),G=q.tolist(),difference=(t-a['T']).tolist(),
                dlog=abs(l-a['logpsi'].real).max(),dgrad=abs(g-a['grad']).max(),
                dT=abs(t-a['T']).max(),points=len(t))
    with (out/(key+'signed.json')).open('x') as file:
        json.dump(result,file,allow_nan=False)
        file.write('\n')
    print(key,result['dlog'],result['dgrad'],result['dT'],q.max())
    assert result['dlog']<1e-7 and result['dgrad']<1e-6 and result['dT']<.0001
