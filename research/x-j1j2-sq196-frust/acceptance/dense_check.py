"""Recompute energies using only the dense JAX state and verifier's NetKet H."""
import json
from pathlib import Path
import sys

import jax
import numpy as np
from qrec_verify.hamiltonians import spin_lattice, spin_model
from qrec_verify.instance import per_site_divisor, record
import state


def check(inputs):
    jax.config.update('jax_enable_x64', True)
    inst = json.loads(Path("instance.json").read_text())
    lattice = spin_lattice(inst)
    _, H, _ = spin_model(**{k:lattice[k] for k in ('n','nn','nnn','J1','J2')})
    params = dict(np.load('state.npz'))
    scale = per_site_divisor(inst)
    assert abs(record(inst)['energy']/scale + .476780) < 1e-12
    assert len(lattice['nn']) == len(lattice['nnn']) == 392
    K = np.zeros_like(params['K'])
    for kind, j in (('nn',1.), ('nnn',.6)):
        for a,b,_ in lattice[kind]:
            K[a,b] = K[b,a] = j
    np.testing.assert_array_equal(K, params['K'])
    fun = jax.jit(state.build(inst))
    def local(x):
        neighbors, elements = H.get_conn(x)
        xall = np.concatenate([x[None],neighbors])
        blocks = np.pad(xall, ((0,-len(xall)%64),(0,0)),mode='edge').reshape(-1,64,196)
        psi = np.concatenate([np.asarray(fun(params,b)) for b in blocks])[:len(xall)]
        y = elements @ np.exp(psi[1:] - psi[0]) / scale
        assert np.isfinite(y) and abs(y.imag)<1.e-9
        return float(y.real)
    for filename in inputs:
        z = np.load(filename)
        config = json.loads(str(z['info']))
        assert config['scale']==.8 and config['quadratic']==.64
        q = z['o'].reshape(-1,5)
        e = q[:,4] / 196
        xs = z['xs'].reshape(-1,196)
        ids = np.unique(np.r_[np.arange(0,len(q),max(1,len(q)//12)),e.argmin(),e.argmax(),
                              q[:,1].argmax(),abs(q[:,3]).argmin()])
        y = np.array([local(xs[i]) for i in ids])
        yield filename,dict(n=len(ids),max_error=float(abs(e[ids]-y).max()),
                            differences=(y-e[ids]).tolist(),flat_indices=ids.tolist())


if __name__=='__main__':
    data = dict(check(sys.argv[1:]))
    print(json.dumps(data,indent=2,allow_nan=False))
    assert max(r['max_error'] for r in data.values()) < 1.e-6
