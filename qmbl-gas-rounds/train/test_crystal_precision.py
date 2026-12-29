"""Run directly from train, optionally passing a 113-electron params.npz."""
from pathlib import Path
import sys

import numpy as np

from engine import Engine
from start import lattice_of


def compare(n, path):
    inst = dict(model='HEG2D', lattice='square', n_sites=n, boundary='P',
                params=dict(N_up=n, N_dn=0, rs=75, twist='Gamma'))
    with np.load(path, allow_pickle=False) as data:
        p = dict(data)
    sites = lattice_of(inst)[1]
    rng = np.random.default_rng(17624)
    x = ((sites + rng.normal(size=(16, n, 2))*0.16)*75).reshape(16,-1)
    ref = Engine(inst, p, 'double').energy(p, x)
    fast = Engine(inst, p, 'float').energy(p, x)
    for batch in (fast, ref):
        assert np.isfinite(batch).all()
    np.testing.assert_array_equal(fast[2], ref[2])
    np.testing.assert_allclose(fast[1], ref[1], rtol=0, atol=1e-7)
    np.testing.assert_allclose(fast[4], ref[4], rtol=1e-8, atol=1e-7)
    error = abs(fast[0]-ref[0])*1e6/n
    print(f'N={n}, max |float - double| = {error.max():.6g} microHa/e', flush=True)
    # Ordered configurations well away from contacts. Test the energy separately
    # because the wave function checks can all pass with a wrong Laplacian.
    np.testing.assert_allclose(error, 0., atol=0.01, rtol=0)


def test_archived_crystal_precision():
    path = Path(__file__).resolve().parents[1]/'states/HEG2D/square_69_P_69_0_75/params.npz'
    compare(69, path)


def test_bcc_against_packaged_jax():
    """Independent reference on rows 0 and 25, including the sampler's log path.

    Constants from JAX 0.8.3 x64 on state.build(inst). For f(x) = log|psi|,
    T = -1e6/(2*N) * (trace(jax.jacrev(jax.grad(f))(x)) + grad(f) @ grad(f)).
    x is in bohr. Keeping constants here avoids compiling a Hessian per worker.
    """
    inst = dict(model='HEG3D', lattice='bcc', n_sites=64, boundary='P',
                params=dict(N_up=64, N_dn=0, rs=80, twist='Gamma'))
    path = Path(__file__).resolve().parents[1]/'states/HEG3D/bcc_64_P_64_0_80/params.npz'
    with np.load(path, allow_pickle=False) as data:
        p = dict(data)
    jitter = np.random.default_rng(62913+64+80).normal(size=(32,64,3))*0.16
    x = ((lattice_of(inst)[1]+jitter)*80).reshape(32,-1)[[0,25]]
    logs = [-85.21032256411159, -81.00172573171565]
    kinetic = np.array([343.3373509916796, 1071.6855277822979])
    for real in ('double','float'):
        eng = Engine(inst,p,real)
        _, la, sign, lap, grad2 = eng.energy(p,x)
        plain, sg, _, _ = eng.run(p,x)
        np.testing.assert_array_equal(sign,sg)
        for values in (plain,la):
            np.testing.assert_allclose(values,logs,rtol=0,atol=1e-7)
        result = -(lap+grad2)*1e6/(2*64*80**2)
        tol = 1e-6 if real=='double' else 0.01
        np.testing.assert_allclose(result,kinetic,rtol=0,atol=tol)
        print(f'BCC {real}, max kinetic gap vs JAX = {max(abs(result-kinetic)):.6g} microHa/e',
              flush=True)


def test_second_order_liquid_uses_double():
    path = Path(__file__).resolve().parents[1]/'states/HEG2D/square_21_P_21_0_5/params.npz'
    inst = dict(model='HEG2D', lattice='square', n_sites=21, boundary='P',
                params=dict(N_up=21, N_dn=0, rs=5, twist='Gamma'))
    with np.load(path, allow_pickle=False) as data:
        p = dict(data)
    assert p['P2'].size
    assert Engine(inst,p).lib._name == Engine(inst,p,'double').lib._name
    assert Engine(inst,p,'float').lib._name != Engine(inst,p).lib._name


if __name__ == '__main__':
    test_archived_crystal_precision()
    test_bcc_against_packaged_jax()
    test_second_order_liquid_uses_double()
    if len(sys.argv) > 1:
        compare(113, sys.argv[1])
