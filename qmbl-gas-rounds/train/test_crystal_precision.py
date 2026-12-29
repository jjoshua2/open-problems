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


if __name__ == '__main__':
    test_archived_crystal_precision()
    if len(sys.argv) > 1:
        compare(113, sys.argv[1])
