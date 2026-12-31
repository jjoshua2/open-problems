"""Files that the author's loader accepts and that 'prove' false floors. Uses the untouched copies in work/. Writes only into work/."""
import os, sys, json, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/work")
import numpy as np, cellproof, proof
src = dict(np.load(HERE + "/../certificates/n7_U8.npz"))
def go(tag, tests, **new):
    d = dict(src, **new); path = f"{HERE}/work/forged.npz"; np.savez(path, **d)
    C = proof.Certificate(*cellproof.load(path))
    for cell, n, exact in tests:
        f, lost = C.floor(cell, n); print(f"{tag}: cell {cell} density {n:.4f} 'proved' {f:.6f}, exact E/V {exact}, {'FALSE FLOOR' if f > exact else 'fine'}", flush=True)
free1 = lambda a, b, N: 2 * np.sort((-2 * (np.cos(2 * np.pi * np.arange(a) / a)[:, None] + np.cos(2 * np.pi * np.arange(b) / b)[None])).ravel())[:N].sum() / (a * b)
lam, rows = src["lam"], src["rows"]
low = [((8, 8, False), 2 / 64, "<= " + "0")]
t = [((8, 8, False), 2 / 64, 0.0)]
go("stored file", t)
go("density row listed twice, multipliers mu - 3 and 3", t, rows=np.concatenate([[0], rows]), lam=np.concatenate([[lam[0] - 3], [3.0], lam[1:]]))
go("density row not first (rows, lam permuted)", t, rows=np.roll(rows, -1), lam=np.roll(lam, -1))
