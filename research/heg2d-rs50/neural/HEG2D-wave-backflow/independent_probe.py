# SPDX-License-Identifier: Apache-2.0
"""Use just the delivered JAX state adapter to verify the near-node sign reversals."""
from pathlib import Path
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
import numpy as np
from flow.states.state import build,build_triads
instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.))
old=jax.jit(build_triads(instance))
new=jax.jit(build(instance))
folder=Path('flow')
for s,b in [(642891,310052),(642892,685120)]:
    params=dict(np.load(folder/f'states/full_{b}.npz'))
    z=np.load(folder/f'probe{s}.npz')
    x=j.asarray(z['midpoints'].reshape(-1,52)*50*np.sqrt(26*np.pi))
    for name,fn in [('old',old),('new',new)]:
        sign,ll=fn(params,x)
        np.testing.assert_array_equal(sign,z[name])
        np.testing.assert_allclose(ll,z[name+'_log'],rtol=0,atol=1e-7)
    assert (z['new']*z['old']==-1).all()
    print(b,len(x),'sign reversals verified')
