"""What the pair terms of the state from theory still lack: the energy (uHa per electron, second order) of the part of the pair amplitude that they cannot hold.
usage: left.py lattice N_up N_dn rs q2max(U, Y) q2max(S, T) Dmax(lifts)"""
import sys
import numpy as np
from derive import Cell

lattice, up, down, rs, *o = sys.argv[1], *[float(a) for a in sys.argv[2:]]; c = Cell(lattice, int(up), int(down), rs, *o); unit = c.b ** 2 / 2 / rs ** 2 / c.N ** 3 * 1e6; rows = []
smooth = c.unlike(); c.like(); many = np.bincount(c.star)
for i, G in enumerate(c.stars[:c.nJ]):
    X, Y = np.meshgrid(c.d[i], c.d[i], indexing='ij'); W = X + Y; root = np.sqrt(W).ravel(); B = np.array([b.ravel() for b in c.basis(i, X, Y)]).T; A = c.amp[i].ravel()
    best = lambda n: A - B[:, :n] @ np.linalg.lstsq(B[:, :n] * root[:, None], A * root, rcond=1e-10)[0]; R = (A - B @ smooth[i][:B.shape[1]]) * (W.ravel() > c.top_lift)
    rows.append([many[i] * unit * (r * r * W.ravel()).sum() for r in (best(1), best(2), best(4), R)])
r = np.array(rows); print(lattice, int(up), int(down), 'rs %g' % rs, 'ranges %g %g %g' % tuple(o), '| left in unlike spins by U %.0f, by U and Y %.0f, by U, Y, S and T %.0f, with lifts %.1f' % tuple(r.sum(0)),
                         '(waves with S and T %.1f, shorter waves %.1f)' % (r[:c.nS, 3].sum(), r[c.nS:, 3].sum()), '| left in like spins by all terms %.1f' % (c.like_left * unit * (2 if down else 1)))
