#!/usr/bin/env python3
"""O-47 primary endpoint: uniform-vs-compressed start dependence per proposal family, from sampler blocks (no scoring needed).
usage: python o47_start.py family:dir_uniform:dir_compressed [burn_blocks] ..."""
import numpy as np, glob, sys, json
KEYS = ['logabs', 'rg', 'mind', 'nb015', 'nb025', 'cluster', 'm2']

def load(d):
    bs = sorted(glob.glob(d + '/block_*.npz'))
    Z = [np.load(b) for b in bs]
    return {k: np.concatenate([z[k] for z in Z]) for k in KEYS}, len(Z)  # (records, chains)

def rhat_parts(segs):
    # segs: list of (n, ) arrays, each a chain segment
    n = min(len(s) for s in segs)
    X = np.array([s[-n:] for s in segs])
    m, n = X.shape
    W = X.var(1, ddof=1).mean(); B = n * X.mean(1).var(ddof=1)
    v = (n - 1) / n * W + B / n
    return float(np.sqrt(v / W)) if W > 0 else np.nan

def split_within(A):
    R = A.shape[0]; h = R // 2
    return rhat_parts([A[:h, c] for c in range(A.shape[1])] + [A[R - h:, c] for c in range(A.shape[1])])

def split_across(A, B):
    return rhat_parts([A[:, c] for c in range(A.shape[1])] + [B[:, c] for c in range(B.shape[1])])

def chain_se(A):
    cm = A.mean(0)
    return float(cm.std(ddof=1) / np.sqrt(len(cm)))

def analyze(fam, du, dc, burn, label=''):
    U, nu = load(du); C, nc = load(dc)
    bu = min(burn, nu // 2); bc = min(burn, nc // 2)
    res = dict(family=fam, blocks_uniform=nu, blocks_compressed=nc, burn_uniform=bu, burn_compressed=bc, metrics={})
    for k in KEYS:
        a = U[k][bu * 10:]; b = C[k][bc * 10:]
        mu, su = a.mean(), chain_se(a); mc, sc = b.mean(), chain_se(b)
        res['metrics'][k] = dict(uniform=mu, se_u=su, compressed=mc, se_c=sc, gap=mc - mu, se_gap=float(np.hypot(su, sc)),
                                 rhat_uniform=split_within(a), rhat_compressed=split_within(b), rhat_across=split_across(a, b))
    # per-chain means of logabs and rg to see stuck chains
    res['chain_logabs_u'] = np.round(U['logabs'][bu * 10:].mean(0), 2).tolist()
    res['chain_logabs_c'] = np.round(C['logabs'][bc * 10:].mean(0), 2).tolist()
    return res

if __name__ == '__main__':
    out = []
    args = sys.argv[1:]
    for spec in args:
        parts = spec.split(':')
        fam, du, dc = parts[:3]; burn = int(parts[3]) if len(parts) > 3 else 0
        r = analyze(fam, du, dc, burn)
        out.append(r)
        print(f"== {fam}: blocks uniform {r['blocks_uniform']} (burn {r['burn_uniform']}), compressed {r['blocks_compressed']} (burn {r['burn_compressed']})")
        print(f"{'metric':8s} {'uniform':>18s} {'compressed':>18s} {'gap(c-u)':>16s} {'z':>6s} {'Rh_u':>6s} {'Rh_c':>6s} {'Rh_across':>9s}")
        for k, m in r['metrics'].items():
            z = m['gap'] / m['se_gap'] if m['se_gap'] > 0 else np.nan
            print(f"{k:8s} {m['uniform']:11.4f} ±{m['se_u']:6.4f} {m['compressed']:11.4f} ±{m['se_c']:6.4f} {m['gap']:+9.4f} ±{m['se_gap']:6.4f} {z:+6.2f} {m['rhat_uniform']:6.3f} {m['rhat_compressed']:6.3f} {m['rhat_across']:9.3f}")
        print('  chain mean logabs uniform   ', r['chain_logabs_u'])
        print('  chain mean logabs compressed', r['chain_logabs_c'])
