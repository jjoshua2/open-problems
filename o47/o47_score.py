#!/usr/bin/env python3
"""O-47 arm scoring: paired savings (reference minus candidate, uHa/e) of the frozen ADJUST arms on direct |psi_shape|^2 samples.
usage: python o47_score.py stride burn_all burn_single burn_mala
Samples: runs/<family>_<start>/scores_s<stride>.npz (scored every stride-th record).
Weights of arm k relative to the sampling state: exp(lw_k - lw_shape)."""
import numpy as np, sys, json, os
H = '/workspace/o47_marginal_start'
ARMS = ['base', 'shape', 'shape_dual', 'eb', 'eb_dual', 'shape_solo']
CONTRASTS = [('shape', 'base', 'ten-term refit vs old 16'), ('shape_dual', 'base', 'ten+compensated vs old 16'),
             ('shape_dual', 'shape', 'increment over ten'), ('eb', 'base', '91-weight refit vs old 16'),
             ('eb_dual', 'base', '91+compensated vs old 16'), ('eb_dual', 'eb', 'increment over 91'),
             ('eb', 'shape', '91 vs ten'), ('shape_solo', 'shape', 'scalar two-coef vs ten')]
stride = int(sys.argv[1]) if len(sys.argv) > 1 else 2
BURN = dict(all=int(sys.argv[2]) if len(sys.argv) > 2 else 20, single=int(sys.argv[3]) if len(sys.argv) > 3 else 3,
            mala=int(sys.argv[4]) if len(sys.argv) > 4 else 4)
DIRS = dict(all=('runs/all_uniform', 'runs/all_compressed'), single=('runs/single_uniform', 'runs/single_compressed'),
            mala=('runs/malafix_uniform', 'runs/malafix_compressed'))
CK = [f'{a}-{b}' for a, b, _ in CONTRASTS]

def load(d, start):
    z = np.load(os.path.join(H, d, f'scores_s{stride}.npz'))
    corr = z['shape'][..., 0]
    R, C = corr.shape
    out = dict(lw={k: (z[k][..., 0] - corr).ravel() for k in ARMS}, E={k: z[k][..., 1].ravel() for k in ARMS},
               lp=z['logshape'].ravel(), rec=np.repeat(z['rec'][:, 0], C), chain=np.tile(np.arange(C), R),
               start=np.full(R * C, start), nblocks=int(z['done_blocks']), R=R, C=C)
    return out

def cat(parts):
    o = dict(lw={}, E={})
    off = 0; ch = []
    for p in parts:
        ch.append(p['chain'] + off); off += p['C']
    for k in ARMS:
        o['lw'][k] = np.concatenate([p['lw'][k] for p in parts]); o['E'][k] = np.concatenate([p['E'][k] for p in parts])
    for f in ['lp', 'rec', 'start']:
        o[f] = np.concatenate([p[f] for p in parts])
    o['chain'] = np.concatenate(ch)
    return o

def wavg(lw, E):
    w = np.exp(lw - lw.max()); w /= w.sum()
    return float((w * E).sum()), w

def sav(D, sel):
    Es = {k: wavg(D['lw'][k][sel], D['E'][k][sel])[0] for k in ARMS}
    return np.array([Es[b] - Es[a] for a, b, _ in CONTRASTS]), Es

def jk_se(D, sel, groups, key):
    vals = []
    for g in groups:
        s2 = sel & ~g
        vals.append(sav(D, s2)[0])
    vals = np.array(vals); n = len(groups)
    return np.sqrt((n - 1) / n * ((vals - vals.mean(0)) ** 2).sum(0))

def rhat_series(D, sel, chains):
    # per scored record mean of E_shape over selected chains
    recs = np.unique(D['rec'][sel])
    X = []
    for c in chains:
        m = sel & (D['chain'] == c)
        order = np.argsort(D['rec'][m])
        X.append(D['E']['shape'][m][order])
    n = min(len(x) for x in X); X = np.array([x[-n:] for x in X])
    h = n // 2
    segs = np.concatenate([X[:, :h], X[:, n - h:]], 0)
    m, nn = segs.shape
    W = segs.var(1, ddof=1).mean(); B = nn * segs.mean(1).var(ddof=1)
    v = (nn - 1) / nn * W + B / nn
    return float(np.sqrt(v / W))

def analyze(parts, burn, label):
    D = cat(parts)
    keep = D['rec'] >= burn * 10
    full, Es = sav(D, keep)
    chains = np.unique(D['chain'])
    se_chain = jk_se(D, keep, [D['chain'] == c for c in chains], None)
    blocks = np.unique(D['rec'][keep] // 10)
    se_block = jk_se(D, keep, [(D['rec'] // 10) == b for b in blocks], None)
    res = dict(label=label, kept_samples=int(keep.sum()), chains=int(len(chains)), blocks=[p['nblocks'] for p in parts], contrasts={}, arms={})
    for i, k in enumerate(CK):
        res['contrasts'][k] = dict(saving=float(full[i]), se_chain=float(se_chain[i]), se_block=float(se_block[i]), se=float(max(se_chain[i], se_block[i])))
    for k in ARMS:
        m, w = wavg(D['lw'][k][keep], D['E'][k][keep])
        chm = np.array([w[(D['chain'][keep] == c)].sum() for c in chains])
        El = D['E'][k][keep]
        # kinetic balance: for an eigenstate <E_L> equals... proxy: weighted variance; report Kish ESS, max weight, peak chain mass
        res['arms'][k] = dict(E=m, ess=float(1 / (len(w) * (w ** 2).sum())), max_weight=float(w.max() * len(w)), peak_chain_mass=float(chm.max()),
                              E_sd=float(np.sqrt((w * (El - m) ** 2).sum())), tail_low=int((El < -20500).sum()), tail_high=int((El > -19000).sum()),
                              lw_min=float(D['lw'][k][keep].min()), lw_max=float(D['lw'][k][keep].max()))
    res['logshape_mean'] = float(D['lp'][keep].mean())
    res['rhat_Eshape_all'] = rhat_series(D, keep, chains)
    starts = np.unique(D['start'])
    if len(starts) == 2:
        sp = {}
        for gi in starts:
            sel = keep & (D['start'] == gi)
            sp[int(gi)] = dict(E={k: wavg(D['lw'][k][sel], D['E'][k][sel])[0] for k in ARMS}, lp=float(D['lp'][sel].mean()))
            sp[int(gi)]['sav'] = sav(D, sel)[0]
            ch = np.unique(D['chain'][D['start'] == gi])
            sp[int(gi)]['se'] = jk_se(D, sel, [D['chain'] == c for c in ch], None)
            res[f'rhat_Eshape_{["uniform","compressed"][gi]}'] = rhat_series(D, sel, ch)
        cs = {}
        for i, k in enumerate(CK):
            u, c = sp[0]['sav'][i], sp[1]['sav'][i]
            sd = float(np.hypot(sp[0]['se'][i], sp[1]['se'][i]))
            cs[k] = dict(uniform=[float(u), float(sp[0]['se'][i])], compressed=[float(c), float(sp[1]['se'][i])], gap=float(c - u), se_gap=sd, z=float((c - u) / sd) if sd > 0 else None)
        res['split'] = dict(arms={k: [sp[0]['E'][k], sp[1]['E'][k]] for k in ARMS}, logshape=[sp[0]['lp'], sp[1]['lp']], contrasts=cs)
    # time split
    kr = np.unique(D['rec'][keep]); mid = kr[len(kr) // 2]
    res['time_split'] = dict(first=sav(D, keep & (D['rec'] < mid))[0].tolist(), second=sav(D, keep & (D['rec'] >= mid))[0].tolist())
    return res

def fmt(res):
    print(f"=== {res['label']}: blocks {res['blocks']}, kept samples {res['kept_samples']}, chains {res['chains']}, mean log|psi_shape| {res['logshape_mean']:.2f}")
    print(f"{'contrast':22s} {'saving':>9s} {'se':>7s} {'se_chain':>8s} {'se_block':>8s}")
    for k, v in res['contrasts'].items():
        print(f"{k:22s} {v['saving']:+9.3f} {v['se']:7.3f} {v['se_chain']:8.3f} {v['se_block']:8.3f}")
    print(f"{'arm':12s} {'E':>11s} {'ESS':>6s} {'maxw*n':>7s} {'peakchain':>9s} {'Esd':>7s} {'tail<-20500':>11s} {'tail>-19000':>11s} {'lw range':>16s}")
    for k, v in res['arms'].items():
        print(f"{k:12s} {v['E']:11.2f} {v['ess']:6.3f} {v['max_weight']:7.2f} {v['peak_chain_mass']:9.3f} {v['E_sd']:7.1f} {v['tail_low']:11d} {v['tail_high']:11d} {v['lw_min']:7.2f} {v['lw_max']:7.2f}")
    print('  R-hat E_shape: all %.3f' % res['rhat_Eshape_all'] + ''.join(f" {nm} {res['rhat_Eshape_'+nm]:.3f}" for nm in ['uniform', 'compressed'] if 'rhat_Eshape_' + nm in res))
    if 'split' in res:
        s = res['split']
        print('  start split (uniform | compressed):')
        for k in ARMS:
            print(f"    E {k:12s} {s['arms'][k][0]:11.2f} | {s['arms'][k][1]:11.2f}   diff {s['arms'][k][1]-s['arms'][k][0]:+.2f}")
        print(f"    logshape     {s['logshape'][0]:11.3f} | {s['logshape'][1]:11.3f}")
        for k, v in s['contrasts'].items():
            print(f"    {k:22s} u {v['uniform'][0]:+8.3f} ±{v['uniform'][1]:.3f}  c {v['compressed'][0]:+8.3f} ±{v['compressed'][1]:.3f}  gap(c-u) {v['gap']:+7.3f} ±{v['se_gap']:.3f} z {v['z']:+.2f}")
    print('  time split first/second half: ' + ' | '.join(f"{k}: {a:+.3f}/{b:+.3f}" for k, a, b in zip(CK, res['time_split']['first'], res['time_split']['second'])))

if __name__ == '__main__':
    allres = {}; fam_parts = {}
    for fam, (du, dc) in DIRS.items():
        parts = []
        for d, gi in [(du, 0), (dc, 1)]:
            try:
                p = load(d, gi)
            except FileNotFoundError:
                print('missing scores', d); continue
            parts.append(p)
            r = analyze([p], BURN[fam], f'{fam} {["uniform","compressed"][gi]}'); fmt(r); allres[f'{fam}_{["uniform","compressed"][gi]}'] = r
        if len(parts) == 2:
            r = analyze(parts, BURN[fam], f'{fam} pooled starts'); fmt(r); allres[f'{fam}_pooled'] = r
            fam_parts[fam] = parts
    json.dump(allres, open(os.path.join(H, f'o47_score_results_s{stride}.json'), 'w'), indent=1, default=float)
