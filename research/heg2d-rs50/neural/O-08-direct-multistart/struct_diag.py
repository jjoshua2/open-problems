import numpy as np, os, json, glob
starts = ['uniform','crystal','compressed']
def load(d):
    bs = sorted(glob.glob(f'{d}/block_*.npz'))
    Z = [np.load(b) for b in bs]
    keys = [k for k in Z[0].files if k not in ('x','acc','sweeps_end')]
    D = {k: np.concatenate([z[k] for z in Z], 0) for k in keys}
    D['S10'] = 0.5*(D['S_1_0']+D['S_0_1'])
    D['S52'] = 0.25*(D['S_5_2']+D['S_5_-2']+D['S_2_5']+D['S_-2_5'])
    return D, len(bs)
def rhat(X):
    # X: (chains, n)
    m, n = X.shape
    if n < 4: return np.nan
    cm = X.mean(1); W = X.var(1, ddof=1).mean(); B = n*cm.var(ddof=1)
    v = (n-1)/n*W + B/n
    return np.sqrt(v/W)
def split_rhat(chains_list):
    # each element (records, chains) -> split each chain in half, pool
    segs = []
    for X in chains_list:
        R = X.shape[0]; h = R//2
        segs.append(X[:h].T); segs.append(X[R-h:].T)
    return rhat(np.concatenate(segs, 0))
Ds = {}; 
for s in starts:
    Ds[s], nb = load('pilot_'+s); print(s, 'blocks', nb, 'records', Ds[s]['rg'].shape)
for burn in (10, 15):
  print('--- burn records', burn)
  for k in ['logabs','rg','m2','S10','S52','mind']:
    row = []
    for s in starts:
        X = Ds[s][k][burn:]
        row.append(f"{s}: {X.mean():.4f}+-{X.mean(1).std(ddof=1)/np.sqrt(X.shape[0]):.4f} rhat={split_rhat([X]):.3f}")
    allc = [Ds[s][k][burn:] for s in starts]
    print(f"{k:7s}", ' | '.join(row), f"| across starts rhat={split_rhat(allc):.3f}")
# per-block trace
for s in starts:
    D = Ds[s]
    print(s, 'rg per block', np.round(D['rg'].reshape(-1,5,16).mean((1,2)),4), 'S52', np.round(D['S52'].reshape(-1,5,16).mean((1,2)),3))
