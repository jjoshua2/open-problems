"""Checkpointed wrapper around o04/decay_conn.py logic (identical computation, saves after each chain)."""
import sys, os, time
sys.path.insert(0, 'o04')
os.chdir('/workspace/o04_phase_rs30/research/heg-periodic-fields')
import env
from pathlib import Path
import numpy as np
from bonds import *
from decay import internal_class
bankdir = Path('o04/banks')
ckdir = Path('/workspace/o04_conn_ckpt')

def run(key):
    final = bankdir / ('dconn' + key + '.npz')
    if final.exists(): print('skip', key, flush=True); return
    z = np.load(bankdir / ('decay' + key + '.npz'))
    bsum = z['bsum']; bcnt = z['bcnt']; redges = z['redges']; dedges = z['dedges']; stride = int(z['stride']); n = int(z['n'])
    y = np.load(bankdir / ('race' + key + '.npy'), mmap_mode='r')
    B, G, V, L = setup(n)
    nch, ns = y.shape[:2]
    hA = np.arange(nch) < nch // 2
    mean = {}
    for h, mask in [(0, hA), (1, ~hA)]:
        s = bsum[mask].sum((0, 1)); c = bcnt[mask].sum((0, 1))
        mean[h] = np.where(c > 0, s / np.maximum(c, 1), 0)
    cls, iu = internal_class(n)
    nR = len(redges) - 1
    disc = np.zeros((nch, nR)); raw = np.zeros((nch, nR)); cnt = np.zeros((nch, nR)); ncfg = np.zeros(nch)
    ck = ckdir / ('ck_' + key + '.npz')
    start = 0
    if ck.exists():
        d = np.load(ck); start = int(d['done'])
        raw[:] = d['raw']; disc[:] = d['disc']; cnt[:] = d['cnt']; ncfg[:] = d['ncfg']
        print(key, 'resume from chain', start, flush=True)
    t0 = time.time()
    for ch in range(start, nch):
        other = 1 if hA[ch] else 0
        mt = mean[other]
        for s in range(0, ns, stride):
            x = np.asarray(y[ch, s, 7:]).reshape(n, 2)
            M = bond_matrix(x[None], B, G, V, n)[0]
            din = np.sqrt((min_image(x[iu[1]] - x[iu[0]], L) ** 2).sum(-1))
            db = np.clip(np.searchsorted(dedges, din, side='right') - 1, 0, len(dedges) - 2)
            mb = mt[cls, db]
            r, d_, c = profile_config(x, M, L, redges, mean_b=mb)
            raw[ch] += r; disc[ch] += d_; cnt[ch] += c; ncfg[ch] += 1
        tmp = ckdir / ('cktmp_' + key + '.npz')
        np.savez(tmp, raw=raw, disc=disc, cnt=cnt, ncfg=ncfg, done=ch + 1)
        os.replace(tmp, ck)
        print(key, 'chain', ch + 1, '/', nch, 'sec', round(time.time() - t0, 1), flush=True)
    np.savez(final, raw=raw, disc=disc, cnt=cnt, ncfg=ncfg, redges=redges, n=n)
    print(key, 'done sec', round(time.time() - t0, 1), flush=True)

if __name__ == '__main__':
    for key in sys.argv[1:]:
        run(key)
