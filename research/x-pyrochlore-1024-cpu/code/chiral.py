import numpy as np, itertools, pair, sys, time
from lat import pyro
# geometry: positions
def geom(kind, ext):
    N, b, c = pyro(kind, ext)
    return N, b, c
def minvec(c, i, j, L):
    d = c[j]-c[i]
    best = d
    for k in itertools.product((-1,0,1), repeat=3):
        dd = d + np.array(k)*L
        if np.linalg.norm(dd) < np.linalg.norm(best)-1e-9: best = dd
    return best
