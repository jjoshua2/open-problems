#!/usr/bin/env python3
"""O-47 endpoint summary: start dependence (uniform vs compressed) per proposal family, paired arm savings,
absolute arm energies, split R-hat (within start, across starts), structural diagnostics, autocorrelation/ESS.
usage: python o47_endpoints.py [stride]   -> prints tables and writes o47_endpoints_s<stride>.json"""
import numpy as np, sys, json, os, glob
H = '/workspace/o47_marginal_start'
stride = int(sys.argv[1]) if len(sys.argv) > 1 else 2
TAG = sys.argv[2] if len(sys.argv) > 2 else 'scores_pre'  # scores_pre = jet at preimage(p); scores = original (jet at flow(p))
OUTTAG = sys.argv[3] if len(sys.argv) > 3 else TAG
ARMS = ['base', 'shape', 'shape_dual', 'eb', 'eb_dual', 'shape_solo']
CONTRASTS = [('shape', 'base'), ('shape_dual', 'base'), ('shape_dual', 'shape'), ('eb', 'base'), ('eb_dual', 'base'),
             ('eb_dual', 'eb'), ('eb', 'shape'), ('shape_solo', 'shape')]
FAMS = {'all': ('runs/all_uniform', 'runs/all_compressed', 20),
        'single': ('runs/single_uniform', 'runs/single_compressed', 3),
        'mala18': ('runs/mala18_uniform', 'runs/mala18_compressed', 11),
        'malafix36': ('runs/malafix_uniform', None, 4)}

def load(d):
    z = np.load(os.path.join(H, d, f'{TAG}_s{stride}.npz'))
    R, C = z['shape'].shape[:2]
    corr = z['shape'][..., 0]
    D = dict(lw={k: z[k][..., 0] - corr for k in ARMS}, E={k: z[k][..., 1] for k in ARMS}, lp=z['logshape'],
             rec=z['rec'][:, 0], R=R, C=C, nblocks=int(z['done_blocks']))
    bl = sorted(glob.glob(os.path.join(H, d, 'block_*.npz')))[:D['nblocks']]
    Z = [np.load(b) for b in bl]
    for k in ['logabs', 'rg', 'mind', 'nb015', 'nb025', 'cluster', 'm2']:
        D[k] = np.concatenate([q[k] for q in Z])
    D['acc'] = [float(q['acc']) for q in Z]
    return D

def wavg(lw, E):
    w = np.exp(lw - lw.max()); w /= w.sum()
    return float((w * E).sum())

def stats(D, b0, b1=None):
    """weighted arm energies and contrast savings on blocks [b0, b1) ; returns vector [E_arms..., savings...]"""
    m = D['rec'] >= b0 * 10
    if b1 is not None: m = m & (D['rec'] < b1 * 10)
    Es = {k: wavg(D['lw'][k][m], D['E'][k][m]) for k in ARMS}
    return np.array([Es[k] for k in ARMS] + [Es[b] - Es[a] for a, b in CONTRASTS]), int(m.sum())

NAMES = ARMS + [f'{a}-{b}' for a, b in CONTRASTS]

def chain_jk(D, b0):
    full, n = stats(D, b0)
    vals = []
    for c in range(D['C']):
        D2 = dict(D); D2['lw'] = {k: np.delete(v, c, 1) for k, v in D['lw'].items()}; D2['E'] = {k: np.delete(v, c, 1) for k, v in D['E'].items()}
        vals.append(stats(D2, b0)[0])
    vals = np.array(vals); C = D['C']
    return full, np.sqrt((C - 1) / C * ((vals - vals.mean(0)) ** 2).sum(0)), n

def block_jk(D, b0):
    full, n = stats(D, b0)
    blocks = np.unique(D['rec'][D['rec'] >= b0 * 10] // 10)
    vals = []
    for b in blocks:
        keep = (D['rec'] // 10) != b
        D2 = dict(D); D2['lw'] = {k: v[keep] for k, v in D['lw'].items()}; D2['E'] = {k: v[keep] for k, v in D['E'].items()}
        D2['rec'] = D['rec'][keep]
        vals.append(stats(D2, b0)[0])
    vals = np.array(vals); nb = len(blocks)
    return np.sqrt((nb - 1) / nb * ((vals - vals.mean(0)) ** 2).sum(0))

def rhat(X):
    # X: (chains, n) ; split chains in halves
    m, n = X.shape
    if n < 4 or m < 1: return float('nan')
    h = n // 2
    segs = np.concatenate([X[:, :h], X[:, n - h:]], 0) if m >= 1 else X
    if segs.shape[0] < 2: return float('nan')
    W = segs.var(1, ddof=1).mean(); B = h * segs.mean(1).var(ddof=1)
    return float(np.sqrt(((h - 1) / h * W + B / h) / W)) if W > 0 else float('nan')

def series_blocks(D, key, b0):
    X = D[key][b0 * 10:]  # records, chains
    return X.T

def acf_ess(x, maxlag=None):
    x = np.asarray(x, float); x = x - x.mean(); n = len(x)
    if n < 8 or x.var() == 0: return float('nan'), float('nan')
    f = np.fft.rfft(x, 2 * n); ac = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
    ac /= ac[0]
    s = 0.0
    for k in range(1, n - 1, 2):  # Geyer initial positive sequence
        p = ac[k] + ac[k + 1]
        if p < 0: break
        s += p
    tau = 1 + 2 * s
    return float(tau), float(n / tau)

out = {}
data = {}
for fam, (du, dc, burn) in FAMS.items():
    for nm, d in [('uniform', du), ('compressed', dc)]:
        if d is None or not os.path.exists(os.path.join(H, d, f'{TAG}_s{stride}.npz')): continue
        D = load(d); data[(fam, nm)] = D
        full, se_c, n = chain_jk(D, burn); se_b = block_jk(D, burn)
        se = np.maximum(se_c, se_b)
        r = dict(blocks=D['nblocks'], burn_blocks=burn, kept=n, acc_mean=float(np.mean(D['acc'][burn:])),
                 values={k: [float(full[i]), float(se[i]), float(se_c[i]), float(se_b[i])] for i, k in enumerate(NAMES)})
        r['rhat'] = {k: rhat(series_blocks(D, k, burn)) for k in ['logabs', 'rg', 'mind', 'nb015', 'cluster']}
        # scored E_shape per record
        Es = D['E']['shape']; m = D['rec'] >= burn * 10
        r['rhat']['E_shape'] = rhat(Es[m].T)
        taus = []
        for c in range(D['C']):
            tau, ess = acf_ess(Es[m][:, c]); taus.append(tau)
        r['E_shape_tau_records_mean'] = float(np.nanmean(taus)); r['E_shape_ess_total'] = float(np.nansum([acf_ess(Es[m][:, c])[1] for c in range(D['C'])]))
        taus = [acf_ess(D['logabs'][burn * 10:, c])[0] for c in range(D['C'])]
        r['logabs_tau_records_mean'] = float(np.nanmean(taus))
        # structural means with chain SE
        for k in ['logabs', 'rg', 'mind', 'nb015', 'nb025', 'cluster']:
            X = D[k][burn * 10:]
            cm = X.mean(0)
            r['struct_' + k] = [float(X.mean()), float(cm.std(ddof=1) / np.sqrt(D['C']))]
        # block trajectory of logabs (equilibration)
        r['logabs_block_means'] = [float(v) for v in D['logabs'].reshape(D['nblocks'], 10, D['C']).mean((1, 2))]
        out[f'{fam}_{nm}'] = r

# pooled and start split
for fam in FAMS:
    if (fam, 'uniform') in data and (fam, 'compressed') in data:
        U, Cc = data[(fam, 'uniform')], data[(fam, 'compressed')]
        burn = FAMS[fam][2]
        ru, rc = out[f'{fam}_uniform'], out[f'{fam}_compressed']
        sp = {}
        for k in NAMES:
            u, su = ru['values'][k][:2]; c, sc = rc['values'][k][:2]
            sd = float(np.hypot(su, sc))
            sp[k] = dict(uniform=u, compressed=c, gap_c_minus_u=c - u, se_gap=sd, z=(c - u) / sd if sd > 0 else None)
        # pooled: combine samples with equal weight (concatenate chains)
        P = dict(C=U['C'] + Cc['C'])
        # handle unequal lengths by trimming to the common record set
        common = np.intersect1d(U['rec'], Cc['rec'])
        iu = np.isin(U['rec'], common); ic = np.isin(Cc['rec'], common)
        P['lw'] = {k: np.concatenate([U['lw'][k][iu], Cc['lw'][k][ic]], 1) for k in ARMS}
        P['E'] = {k: np.concatenate([U['E'][k][iu], Cc['E'][k][ic]], 1) for k in ARMS}
        P['rec'] = common
        full, se_c, n = chain_jk(P, burn); se_b = block_jk(P, burn)
        # cross-start split R-hat: all 16 chains pooled
        cross = {}
        for k in ['logabs', 'rg', 'mind']:
            a = U[k]; b = Cc[k]
            cm = np.intersect1d(np.arange(len(a)), np.arange(len(b)))
            aa = a[burn * 10:]; bb = b[burn * 10:]; nn2 = min(len(aa), len(bb))
            X = np.concatenate([aa[-nn2:], bb[-nn2:]], 1).T
            cross[k] = rhat(X)
        Eu = U['E']['shape'][U['rec'] >= burn * 10]; Ec = Cc['E']['shape'][Cc['rec'] >= burn * 10]
        nn = min(len(Eu), len(Ec))
        cross['E_shape'] = rhat(np.concatenate([Eu[-nn:], Ec[-nn:]], 1).T)
        out[f'{fam}_pooled'] = dict(kept=n, values={k: [float(full[i]), float(max(se_c[i], se_b[i]))] for i, k in enumerate(NAMES)},
                                    split=sp, cross_start_rhat=cross)
json.dump(out, open(os.path.join(H, f'o47_endpoints_{OUTTAG}_s{stride}.json'), 'w'), indent=1)

def f(v): return '%+8.3f +- %5.3f' % (v[0], v[1])
for key, r in out.items():
    if key.endswith('_pooled'): continue
    print(f"=== {key}: blocks {r['blocks']} burn {r['burn_blocks']} kept {r['kept']} acc {r['acc_mean']:.3f}")
    print('   abs E: ' + '  '.join(f"{k} {r['values'][k][0]:.2f}+-{r['values'][k][1]:.2f}" for k in ARMS))
    for a, b in CONTRASTS:
        k = f'{a}-{b}'; print(f"   {k:20s} {f(r['values'][k])}  (chain {r['values'][k][2]:.3f}, block {r['values'][k][3]:.3f})")
    print('   rhat ' + ' '.join(f'{k} {v:.3f}' for k, v in r['rhat'].items()) + f"  tau(E) {r['E_shape_tau_records_mean']:.2f} ESS(E) {r['E_shape_ess_total']:.0f} tau(logabs) {r['logabs_tau_records_mean']:.2f}")
    print('   struct ' + '  '.join(f"{k[7:]} {r[k][0]:.4f}+-{r[k][1]:.4f}" for k in r if k.startswith('struct_')))
for key, r in out.items():
    if not key.endswith('_pooled'): continue
    print(f"=== {key}: kept {r['kept']}; cross-start split R-hat " + ' '.join(f'{k} {v:.3f}' for k, v in r['cross_start_rhat'].items()))
    print('   pooled abs E: ' + '  '.join(f"{k} {r['values'][k][0]:.2f}+-{r['values'][k][1]:.2f}" for k in ARMS))
    for k in NAMES:
        s = r['split'][k]
        print(f"   {k:20s} pooled {f(r['values'][k])} | u {s['uniform']:+9.3f} c {s['compressed']:+9.3f} gap(c-u) {s['gap_c_minus_u']:+8.3f} +- {s['se_gap']:.3f} z {s['z']:+.2f}")
