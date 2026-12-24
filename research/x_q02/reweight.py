"""Cross log-amplitudes and paired reweighting between the two directly sampled banks."""
import numpy as np, glob, sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from engine import State
os.makedirs('cross', exist_ok=True)
S = {t: State(t) for t in ('star', 'pr52')}
for bank in ('star', 'pr52'):
    for f in sorted(glob.glob(f'blocks_{bank}/block_*.npz')):
        o = 'cross/' + bank + '_' + os.path.basename(f)
        if os.path.exists(o): continue
        x = np.load(f)['x'].reshape(-1, 42)
        other = 'pr52' if bank == 'star' else 'star'
        np.savez(o, logpsi_other=S[other].logpsi(x))
def bank(b):
    fs = sorted(glob.glob(f'blocks_{b}/block_*.npz'))
    x = np.concatenate([np.load(f)['x'] for f in fs], 1)
    lp = np.concatenate([np.load(f)['logpsi'] for f in fs], 1)
    e = np.concatenate([np.load(f)['eloc'] for f in fs], 1)
    lo = np.concatenate([np.load('cross/' + b + '_' + os.path.basename(f))['logpsi_other'].reshape(lp.shape[0], -1) for f in fs], 1)
    return lp, lo, e
def ratio_est(w, e_num, base):
    # chain-blocked ratio difference estimator; returns per-chain sums
    pass
res = {}
for b in ('star', 'pr52'):
    lp, lo, e = bank(b)
    C = lp.shape[0]
    if b == 'star':   # samples from star, reweight to pr52: w = |psi_pr52/psi_star|^2
        w = np.exp(2 * (lo - lp))
        # energy of pr52 on these configs via reweighting needs E_loc of pr52; skip, use only for ESS
    else:
        w = np.exp(2 * (lo - lp))
    wn = w / w.mean()
    ess = w.sum()**2 / (w**2).sum() / w.size
    res[b] = dict(samples=int(w.size), ess_fraction_other=float(ess), max_w=float(wn.max()), logratio_std=float((lo - lp).std()),
                  chains_share_max=float(w.sum(1).max() / w.sum()))
print(json.dumps(res, indent=1))
