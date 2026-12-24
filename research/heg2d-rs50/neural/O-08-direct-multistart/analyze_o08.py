import numpy as np, os, glob, json
U = 1e6/26
starts = ['uniform','crystal','compressed']
burn_blocks = int(os.environ.get('BURN_BLOCKS', '2'))
def rhat(X):
    m, n = X.shape
    if n < 4 or m < 2: return np.nan
    W = X.var(1, ddof=1).mean(); B = n*X.mean(1).var(ddof=1)
    return np.sqrt(((n-1)/n*W + B/n)/W)
def split_rhat(Xs):
    segs = []
    Rm = min(X.shape[0] for X in Xs)
    for X in Xs:  # (records, chains)
        X = X[:Rm]
        R = X.shape[0]; h = R//2
        if h < 2: return np.nan
        segs += [X[:h].T, X[R-h:].T]
    return rhat(np.concatenate(segs, 0))
def ess_chain(x):
    # initial positive sequence on 1d series
    n = len(x); x = x - x.mean(); v = np.dot(x, x)/n
    if v == 0: return n
    s = 0.0
    for lag in range(1, n-1):
        rho = np.dot(x[:-lag], x[lag:])/(n*v)
        if rho < 0: break
        s += rho
    return n/(1+2*s)
out = {}
Es = {}; Ds = {}
for s in starts:
    d = 'pilot_'+s
    Eb = []; recb = []
    b = 0
    while os.path.exists(f'{d}/eblock_{b:03d}_s2.npz'):
        z = np.load(f'{d}/eblock_{b:03d}_s2.npz')
        if bool(z['complete']):
            Eb.append((b, z['e'].reshape(len(z['recs']), int(z['chains']))*U, z['recs']))
        b += 1
    partial = [f for f in glob.glob(f'{d}/eblock_*_s2.npz') if not bool(np.load(f)['complete'])]
    use = [(bb, E) for bb, E, r in Eb if bb >= burn_blocks]
    allb = [bb for bb, E, r in Eb]
    print(f'{s}: complete eblocks {allb}, partial {[os.path.basename(p)+":"+str(len(np.load(p)["e"])) for p in partial]}, used (block>={burn_blocks}) {[bb for bb,_ in use]}')
    if use:
        Es[s] = np.concatenate([E for _, E in use], 0)  # (records, chains)
    # structure
    bs = sorted(glob.glob(f'{d}/block_*.npz'))
    Z = [np.load(f) for f in bs]
    D = {k: np.concatenate([z[k] for z in Z], 0) for k in Z[0].files if k not in ('x','acc','sweeps_end')}
    D['S10'] = 0.5*(D['S_1_0']+D['S_0_1'])
    D['S52'] = 0.25*(D['S_5_2']+D['S_5_-2']+D['S_2_5']+D['S_-2_5'])
    Ds[s] = D

def summarize(E):
    R, Cn = E.shape
    chain_means = E.mean(0)
    m = chain_means.mean()
    se_chain = chain_means.std(ddof=1)/np.sqrt(Cn)
    # block means over time (each record), with autocorrelation
    rec = E.mean(1)
    ess = ess_chain(rec)
    se_time = rec.std(ddof=1)/np.sqrt(max(ess, 1))
    # jackknife over chains
    return m, se_chain, se_time, ess, R
res = {}
for s in Es:
    m, sec, set_, ess, R = summarize(Es[s])
    res[s] = (m, sec)
    print(f'  {s}: E = {m:.2f} +- {sec:.2f} (chain scatter) ; time-block se {set_:.2f} (ESS {ess:.1f} of {R} scored records); per-chain means std {Es[s].mean(0).std(ddof=1):.2f}')
if len(Es) >= 2:
    # pooled: treat all chains of all starts as chains
    cm = np.concatenate([Es[s].mean(0) for s in Es]); m = cm.mean(); se = cm.std(ddof=1)/np.sqrt(len(cm))
    # start-level scatter
    ms = np.array([res[s][0] for s in res])
    print(f'POOLED ({list(Es)}): E = {m:.2f} +- {se:.2f} (all-chain scatter, {len(cm)} chains); start means {np.round(ms,2)}')
    # inverse-variance combination of starts
    w = np.array([1/res[s][1]**2 for s in res]); iv = (w*ms).sum()/w.sum(); ivse = np.sqrt(1/w.sum())
    chi2 = (w*(ms-iv)**2).sum()
    print(f'  inverse-variance combination {iv:.2f} +- {ivse:.2f}, chi2 {chi2:.2f} / {len(ms)-1} dof')
    print(f'  energy split R-hat across all starts/chains: {split_rhat([Es[s] for s in Es]):.3f}')
    for s in Es: print(f'  energy split R-hat within {s}: {split_rhat([Es[s]]):.3f}')
    for ref, name in [(-19824.95, 'balance bridge -19824.95+-1.11'), (-19825.06, 'PR15 verifier -19825.06+-1.43')]:
        print(f'  pooled - {name}: {m-ref:+.2f}')
print('--- structure (records after burn', burn_blocks*5, ')')
burn = burn_blocks*5
for k in ['logabs','rg','S10','S52','m2']:
    parts = []
    for s in starts:
        X = Ds[s][k][burn:]
        parts.append(f"{s} {X.mean():.4f} rh {split_rhat([X]):.3f}")
    Xa = split_rhat([Ds[s][k][burn:] for s in starts])
    print(f'{k:7s}', ' | '.join(parts), f'| all-starts rh {Xa:.3f}')
