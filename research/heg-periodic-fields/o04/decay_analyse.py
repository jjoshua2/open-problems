"""Connected disjoint bond profiles. Connected subtraction uses split-sample bond means by (spin class, internal separation bin)."""
import env, sys, json
from pathlib import Path
from bonds import *
bankdir = Path('o04/banks')

def profile(key, n_scale=True):
    z = np.load(bankdir / ('decay' + key + '.npz'))
    raw = z['raw']; cnt = z['cnt']; bsum = z['bsum']; bcnt = z['bcnt']; redges = z['redges']; dedges = z['dedges']
    n = int(z['n']); nch = raw.shape[0]
    # per-config averages
    nconf_chain = None
    # bond mean tables for halves: use opposite half for each chain? use global halves excluding nothing (split by half index)
    # mean bond for (class, dbin) from half h
    mean = np.zeros((2, 3, bsum.shape[-1]), complex)
    for h in range(2):
        s = bsum[:, h].sum(0); c = bcnt[:, h].sum(0)
        mean[h] = np.where(c > 0, s / np.maximum(c, 1), 0)
    return dict(raw=raw, cnt=cnt, bsum=bsum, bcnt=bcnt, mean=mean, redges=redges, dedges=dedges, n=n)

if __name__ == '__main__':
    for key in sys.argv[1:]:
        p = profile(key)
        raw = p['raw']; cnt = p['cnt']
        n = p['n']
        # number of configs per chain: cnt totals? just print raw/cnt? raw is sum over configs
        print(key, 'n', n, 'bins', np.round(p['redges'], 2))
        print(' raw sum per chain mean', raw.sum(1).mean(), ' total raw', raw.sum())
