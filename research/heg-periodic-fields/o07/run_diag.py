"""Run O-07 diagnostics on a bank. usage: run_diag.py KEY N BANKDIR OUTJSON"""
import env, sys, json, os, time
import numpy as np
import diag
from diag import *
import cell128 as c
from cell128 import *

def geometry(n, r, twist):
    if n == 64:
        m = Cell('PM', r); L = m.parent.s.L; return L, m.sites[:16]
    m = Cell128('PM', r, twist); return fc.L, m.sites[:32]

def main(key, n, twist, bankdir, outfn, stride=3):
    L, sites = geometry(n, 32, twist)
    y = np.load(os.path.join(bankdir, key + '.npy'), mmap_mode='r')
    y = y[:, ::stride]
    nch, ns = y.shape[:2]
    x = np.asarray(y[:, :, 7:]).reshape(-1, n, 2)
    LOC = []; BINS = []; P6 = []
    Lmax = 0.5 * min(np.linalg.norm(L[0]), np.linalg.norm(L[1]), np.linalg.norm(L[0] + L[1]), np.linalg.norm(L[0] - L[1]))
    edges = [(4, 5.2), (5.2, 6.6), (6.6, 7.6), (7.6, 10.), (6.6, 1e9)]
    if n > 64: edges += [(10., 13.), (7.6, 1e9)]
    t0 = time.time()
    for i in range(0, len(x), 24 if n == 64 else 8):
        b = batch(x[i:i + (24 if n == 64 else 8)], L, sites)
        LOC.append(local_stats(b)); P6.append(b['psi6'])
        BINS.append(np.stack([pairs_stats(b, lo, min(hi, 1e9)) for lo, hi in edges], 1))
    LOC = np.concatenate(LOC).reshape(nch, ns, 6); BINS = np.concatenate(BINS).reshape(nch, ns, len(edges), 12); P6 = np.concatenate(P6).reshape(nch, ns)
    res = dict(key=key, n=n, twist=twist, samples=[int(nch), int(ns)], stride=stride, Lmax=float(Lmax), edges=[list(map(float, e)) for e in edges])
    loc = connected(LOC, 'local')
    res['local'] = {k: err(v) for k, v in loc.items()}
    res['bins'] = []
    for k in range(len(edges)):
        cc = connected(BINS[:, :, k], 'bins')
        res['bins'].append({kk: err(vv) for kk, vv in cc.items()})
    # global |psi6|^2 per configuration averaged, and connected bond-orientational? report mean |<psi6>|^2 vs <|psi6|^2>
    m6 = P6.mean()
    res['psi6_absmean2'] = float(abs(P6.mean()) ** 2); res['psi6_meanabs2'] = float((abs(P6) ** 2).mean())
    # energy
    e = np.asarray(y[:, :, 5]); res['E'] = err(leave(e))
    res['seconds'] = time.time() - t0
    json.dump(res, open(outfn, 'w'), indent=1)
    np.savez(outfn.replace('.json', '.npz'), LOC=LOC, BINS=BINS, P6=P6)
    g = res['local']['gap']
    print(key, 'E', np.round(res['E'], 3), 'gap(pp)', np.round(np.array(g) * 100, 3), 'sec', round(res['seconds']), flush=True)
    for e_, bb in zip(edges, res['bins']):
        print('  bin', e_, {k: np.round(np.array(bb[k]) * 1e6, 1).tolist() for k in ['hex', 'axis', 'one', 'both']}, flush=True)

if __name__ == '__main__':
    key, n, twist, bankdir, outfn = sys.argv[1:6]
    main(key, int(n), int(twist), bankdir, outfn)
