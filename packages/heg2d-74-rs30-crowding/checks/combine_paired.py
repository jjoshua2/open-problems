"""Combine paired runs: python combine_paired.py P1.npz ... Positive gain means the packaged state is lower."""
import sys
from native import *
_, _, c = load()
Z = [np.load(f) for f in sys.argv[1:]]
def gain(zs):
    E, u, kin, sign, grad = (np.concatenate([z[k] for z in zs]) for k in ("E", "u", "kin", "sign", "grad"))
    w = 1 / (c + grad)
    v = w * np.exp(2 * (u - u.mean()))
    a, b, d, e = (v * (E + kin)).sum(1), v.sum(1), (w * E).sum(1), w.sum(1)
    j = (a.sum() - a) / (b.sum() - b) - (d.sum() - d) / (e.sum() - e)
    m = len(a)
    return (a.sum() / b.sum() - d.sum() / e.sum(), np.sqrt((m - 1) / m * ((j - j.mean()) ** 2).sum()),
            v.mean() ** 2 / (v * v).mean(), (sign > 0).all(), E.size)
for f, z in zip(sys.argv[1:], Z):
    print(f.split("/")[-1], "gain %.3f +- %.3f, effective fraction %.3f, all signs equal %s, %d configurations" % gain([z]))
print("all runs", "gain %.3f +- %.3f, effective fraction %.3f, all signs equal %s, %d configurations" % gain(Z))
