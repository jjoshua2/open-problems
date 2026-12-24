"""Translation projection of pinned stripe banks (momentum.py estimator, evaluated at the bank's own rs and parameters).
Works for 64e (tri.so) and 128e (large.so). Saves per-chain projected and pinned energies for paired comparisons."""
import env, sys, json, os
from pathlib import Path
import numpy as np
import cell128 as c
from cell128 import *
from itertools import product
out = Path('o04/data'); bankdir = Path('o04/banks')

def project(key, n, r, p, site, rep=2, seed=0):
    y = np.load(bankdir / ('race' + key + '.npy'))
    assert (y.shape[-1] - 7) // 2 == n
    lib = ct.CDLL('./competition/' + ('large' if n == 128 else 'tri') + '.so')
    lib.fermion.argtypes = fn.argtypes; lib.fermion.restype = None
    p = np.ascontiguousarray(p, float); site = np.ascontiguousarray(site)
    def ev(x):
        x = np.ascontiguousarray(x.reshape(-1, 2 * n)); z = np.empty((len(x), 2 * n + 3))
        lib.fermion(2, n, float(r), p.ctypes.data, site.ctypes.data, 0, len(x), 0, 0, 0, .1, x.ctypes.data, z.ctypes.data, None)
        assert np.isfinite(z).all(); return z
    Nch, ns = y.shape[:2]; N = Nch * ns
    x = y[:, :, 7:].reshape(N, n, 2)
    L = (fc.a.copy()); L[0] *= 2          # stripe: translation by one lattice spacing flips sublattice; use doubled primitive vector along a1 (as momentum.py)
    if n == 128:
        pass
    rng = np.random.default_rng(seed); sig = np.sqrt(2 / (p[0] * n))
    z = rng.normal(size=(rep * N, 2)) * sig @ np.linalg.inv(L); z -= np.rint(z)
    mask = rng.random(rep * N) < .03; z[mask] = rng.random((mask.sum(), 2)) - .5
    u = z @ L; density = np.zeros(rep * N)
    for d in product(range(-2, 3), repeat=2):
        density += np.exp(-np.sum((u + np.array(d) @ L) ** 2, axis=-1) / (2 * sig * sig))
    density = .97 * density + .03 * (2 * np.pi * sig ** 2) / np.linalg.det(L)
    j = rng.choice([-1, 0, 1], rep * N, p=[.04, .92, .04])
    def all3(t):
        d = ((t - j[:, None]) * u / 2).reshape(rep, N, 1, 2)
        parts = []
        for s in range(0, rep * N, 4000):
            xx = (np.tile(x, (rep, 1, 1)) + d.reshape(rep * N, 1, 2))[s:s + 4000]
            parts.append(ev(xx))
        return np.concatenate(parts)
    l, m, rr = map(all3, [-1, 0, 1])
    den = np.logaddexp(np.log(.92) + 2 * m[:, 0], np.log(.04) + np.logaddexp(2 * l[:, 0], 2 * rr[:, 0]))
    W = l[:, 2] * rr[:, 2] * np.exp(l[:, 0] + rr[:, 0] - den) / density
    def lap(q): return q[:, 1] + np.sum(q[:, 3:] ** 2, axis=1)
    K = 5e5 / n / r ** 2
    # per configuration (averaged over the rep translations)
    a = W.reshape(rep, N).mean(0)
    b = (-.5 * W * (lap(l) + lap(rr))).reshape(rep, N).mean(0)
    V = y[:, :, 4].ravel()
    Ep = y[:, :, 5].ravel()
    per = dict(num=(a * V + K * b).reshape(Nch, ns), den=a.reshape(Nch, ns), Ep=Ep.reshape(Nch, ns))
    return per, dict(negative=float((W < 0).mean()), Wmax=float(abs(W).max() / W.mean()))

def stats(per):
    num = per['num'].mean(1); den = per['den'].mean(1); Ep = per['Ep'].mean(1)
    Eproj = num.sum() / den.sum()
    # chain jackknife
    k = len(num); jp = []; je = []; jd = []
    for i in range(k):
        idx = np.arange(k) != i
        jp.append(num[idx].sum() / den[idx].sum()); je.append(Ep[idx].mean()); jd.append(num[idx].sum() / den[idx].sum() - Ep[idx].mean())
    se = lambda v: float(np.std(v, ddof=1) * np.sqrt(k - 1))
    return dict(Eproj=[float(Eproj), se(jp)], Epinned=[float(Ep.mean()), se(je)], gain=[float(Ep.mean() - Eproj), se(jd)],
                chain_proj=jp, chain_pin=je)

if __name__ == '__main__':
    res = {}
    for key in sys.argv[1:]:
        if key.startswith('L'):
            nm = key[1:]; base, j = nm.split('_'); name = base.rstrip('0123456789'); r = int(base[len(name):])
            rec = json.loads((out / (key + '.json')).read_text()); p = rec['history'][-1]['p']
            m = Cell128(name, r, int(j)); site = m.sites; n = 128
        else:
            name = key.rstrip('0123456789'); r = int(key[len(name):])
            rec = json.loads((out / (key + '.json')).read_text()); p = rec['history'][-1]['p']
            m = Cell(name, r); site = m.sites; n = 64
        per, info = project(key, n, r, p, site, seed=417000 + len(key))
        st = stats(per); st.update(info)
        np.savez(bankdir / ('proj' + key), **per)
        res[key] = st
        print(key, 'proj', np.round(st['Eproj'], 2), 'pinned', np.round(st['Epinned'], 2), 'gain', np.round(st['gain'], 2), 'neg', round(info['negative'], 4), flush=True)
        pf = out / 'projection.json'
        old = json.loads(pf.read_text()) if pf.exists() else {}
        old.update({key: {k: v for k, v in st.items()}})
        pf.write_text(json.dumps(old, indent=1))
