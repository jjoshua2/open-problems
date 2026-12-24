"""Connected spatial profile of disjoint bond products.
For each configuration, bonds are classified by (spin class, internal-separation bin). The disconnected expectation of a bond
is estimated from the OTHER half of the samples (split-sample), as a function of class and internal separation.
disc(R) = sum_{disjoint pairs in bin R} Re[ m_a conj(m_b) ], evaluated with the split means (per configuration, depends on geometry).
Here we approximate disc by re-using the stored per-chain sums only through a second pass over configurations."""
import env, sys, os, json, time
from pathlib import Path
from bonds import *
from decay import internal_class
bankdir = Path('o04/banks')

def run(key):
    z = np.load(bankdir / ('decay' + key + '.npz'))
    bsum = z['bsum']; bcnt = z['bcnt']; redges = z['redges']; dedges = z['dedges']; stride = int(z['stride']); n = int(z['n'])
    y = np.load(bankdir / ('race' + key + '.npy'), mmap_mode='r')
    B, G, V, L = setup(n)
    nch, ns = y.shape[:2]
    # split halves by chain: half A = first half of chains, half B = rest. mean from opposite half.
    hA = np.arange(nch) < nch // 2
    mean = {}
    for h, mask in [(0, hA), (1, ~hA)]:
        s = bsum[mask].sum((0, 1)); c = bcnt[mask].sum((0, 1))
        mean[h] = np.where(c > 0, s / np.maximum(c, 1), 0)
    cls, iu = internal_class(n)
    nR = len(redges) - 1
    disc = np.zeros((nch, nR)); raw = np.zeros((nch, nR)); cnt = np.zeros((nch, nR)); ncfg = np.zeros(nch)
    t0 = time.time()
    for ch in range(nch):
        other = 1 if hA[ch] else 0   # mean estimated from the opposite half
        mt = mean[other]
        for s in range(0, ns, stride):
            x = np.asarray(y[ch, s, 7:]).reshape(n, 2)
            M = bond_matrix(x[None], B, G, V, n)[0]
            din = np.sqrt((min_image(x[iu[1]] - x[iu[0]], L) ** 2).sum(-1))
            db = np.clip(np.searchsorted(dedges, din, side='right') - 1, 0, len(dedges) - 2)
            mb = mt[cls, db]
            r, d, c = profile_config(x, M, L, redges, mean_b=mb)
            raw[ch] += r; disc[ch] += d; cnt[ch] += c; ncfg[ch] += 1
    np.savez(bankdir / ('dconn' + key), raw=raw, disc=disc, cnt=cnt, ncfg=ncfg, redges=redges, n=n)
    print(key, 'sec', round(time.time() - t0, 1), flush=True)

if __name__ == '__main__':
    for key in sys.argv[1:]:
        if (bankdir / ('dconn' + key + '.npz')).exists(): print('skip', key); continue
        run(key)
