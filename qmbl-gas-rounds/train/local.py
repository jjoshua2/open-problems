"""python local.py IN.npz OUT.npz [stars] [wide]: gives a crystal the terms with the lattice as each electron sees it around itself (coefficients zero), for the first `stars` stars of its waves,
with windows that end at `wide` (by default where the other sums over neighbours end). Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys

from train import *


if __name__ == '__main__':
    s, inst, p = load(sys.argv[1])
    p = complete(p)
    wide = float(sys.argv[4]) if len(sys.argv) > 4 else float(p.get('reach', Engine(inst, p).cell.rc))
    p = {**p, **seen(p, int(sys.argv[3]) if len(sys.argv) > 3 else 1, wide)}
    E, G = Engine(inst, p), p['e0'].size
    x, _, _ = E.sample(p, s['x'], float(s['tau']), 20, 11)
    mean, spread = E.means(p, x)
    for r in range(E.rounds):
        p[f'q{r}'] = mean[r, G:]
    np.savez(sys.argv[2], **{**s, 'x': x, **{'p_' + k: v for k, v in p.items()}})
    print(p['q0'].size, 'sums, windows end at %.2f rs, %d numbers in all; means' % (wide, E.size), np.round(mean[:, G:], 2).tolist(), 'spreads', np.round(spread[:, G:], 2).tolist())
