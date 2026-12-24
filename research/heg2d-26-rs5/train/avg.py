"""python avg.py IN.npz OUT.npz : the running average of a training as a start for another one"""

import sys, numpy as np
from vmc import flat, unflat

z = dict(np.load(sys.argv[1], allow_pickle=True))
keys = [str(k) for k in z['keys']]
p = {k[2:]: v for k, v in z.items() if k.startswith('p_')}
q = unflat(z['avg'], p, keys)
np.savez(sys.argv[2], cfg=z['cfg'], x=z['x'], **{'p_' + k: v for k, v in q.items()})
