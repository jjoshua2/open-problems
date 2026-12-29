# SPDX-License-Identifier: Apache-2.0
"""Independent exact derivatives of the submitted JAX function on small samples."""
import importlib.util
import json
import sys
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np

jax.config.update('jax_enable_x64',True)
out=Path('window21/data')
model=Path(sys.argv[1]).resolve()
key=sys.argv[2]
spec=importlib.util.spec_from_file_location('frozen',model)
module=importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
assert jax.default_backend()=='cpu'
f=module.build(json.loads((out/'instance30.json').read_text()))
with np.load(out/(key+'.npz'),allow_pickle=False) as a:
    params={k:jnp.asarray(a[k]) for k in a}


def single(x):
    return f(params,x[None])[1][0]


@jax.jit
def point(x):
    sign,log=f(params,x[None])
    g=jax.grad(single)(x)
    T=-5.e5/21*(jnp.dot(g,g)+jnp.trace(jax.hessian(single)(x)))
    return sign[0],log[0],g,T


with np.load(out/(key+'ref.npz'),allow_pickle=False) as a:
    values=[point(x) for x in a['x']]
    h,l,g,t=[np.asarray(v) for v in zip(*values)]
    assert t.dtype==g.dtype==l.dtype==np.float64
    np.testing.assert_array_equal(h,np.where(a['logpsi'].imag!=0,-1,1))
    d=dict(points=len(l),jax=jax.__version__,dlog=abs(l-a['logpsi'].real).max(),
           dgrad=abs(g-a['grad']).max(),dT=abs(t-a['T']).max(),T=t.tolist())
    raw=json.dumps(d,allow_nan=False)
    print(raw)
    (out/(key+'jax.json')).write_text(raw+'\n')
    assert d['dlog']<1e-7 and d['dgrad']<1e-6 and d['dT']<.0001
