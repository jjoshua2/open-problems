"""Spatial profiles of connected disjoint spin-quadrupole bond correlations. Per-chain accumulation, restartable."""
import env, sys, os, json, time
from pathlib import Path
from bonds import *

bankdir = Path('o04/banks'); out = Path('o04/data')

def load_configs(key):
    y = np.load(bankdir / ('race' + key + '.npy'), mmap_mode='r')
    n = (y.shape[-1] - 7) // 2
    return y, n

def internal_class(n):
    s = np.where(np.arange(n) < n // 2, 0, 1)
    iu = np.triu_indices(n, 1)
    return s[iu[0]] + s[iu[1]], iu   # 0 uu, 1 ud, 2 dd

def run(key, stride=8, dbin=0.5, rbin=0.5, maxr=None):
    y, n = load_configs(key)
    B, G, V, L = setup(n)
    nch, ns = y.shape[:2]
    # max midpoint separation: half of longest cell diameter; use min image so limit is half
    Linv = np.linalg.inv(L)
    diam = max(np.linalg.norm(L[0]), np.linalg.norm(L[1]), np.linalg.norm(L[0] + L[1]), np.linalg.norm(L[0] - L[1]))
    maxr = maxr or diam / 2 + 0.01
    redges = np.arange(0, maxr + rbin, rbin)
    dedges = np.arange(0, diam / 2 + dbin + 1e-9, dbin)
    cls, iu = internal_class(n)
    nR = len(redges) - 1; nD = len(dedges) - 1
    raw = np.zeros((nch, nR)); cnt = np.zeros((nch, nR))
    # bond means by (class, internal distance bin), per chain, split halves (0/1) for split-sample means
    bsum = np.zeros((nch, 2, 3, nD), complex); bcnt = np.zeros((nch, 2, 3, nD))
    # store per-config bond internal bin & class? recompute
    t0 = time.time(); nconf = 0
    for ch in range(nch):
        for s in range(0, ns, stride):
            x = np.asarray(y[ch, s, 7:]).reshape(n, 2)
            M = bond_matrix(x[None], B, G, V, n)[0]
            r, d, c = profile_config(x, M, L, redges)
            raw[ch] += r; cnt[ch] += c
            Mb = M[iu]
            din = np.sqrt((min_image(x[iu[1]] - x[iu[0]], L) ** 2).sum(-1))
            db = np.clip(np.searchsorted(dedges, din, side='right') - 1, 0, nD - 1)
            half = (s // stride) % 2
            np.add.at(bsum[ch, half], (cls, db), Mb)
            np.add.at(bcnt[ch, half], (cls, db), 1)
            nconf += 1
    np.savez(bankdir / ('decay' + key), raw=raw, cnt=cnt, bsum=bsum, bcnt=bcnt, redges=redges, dedges=dedges, stride=stride, n=n)
    print(key, 'configs', nconf, 'sec', round(time.time() - t0, 1), flush=True)

if __name__ == '__main__':
    stride = int(os.environ.get('STRIDE', 8))
    for key in sys.argv[1:]:
        if (bankdir / ('decay' + key + '.npz')).exists(): print('skip', key); continue
        run(key, stride=stride)
