import numpy as np, itertools, pair, mf
from mf import *
kind, ext = 'pyrochlore-cubic', (1,1,1)
N, b, c = pyro(kind, ext)
for signs in itertools.product((1,-1), repeat=3):
    h = hop(kind, ext, signs)
    f, gap, e = fs(h)
    print(signs, 'gap', round(gap,5), 'eigs', np.round(np.unique(np.round(e,4)),4))
