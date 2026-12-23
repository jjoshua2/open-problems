"""Paired gain from directly sampled dressed states: E[psi'] on its own samples minus E[psi] reweighted back from the same samples."""
import sys, numpy as np, fit
def paired(o, t, w, m=-31944.):
    chi = -t * w * np.tanh((o[..., 0] - m) / w); q = np.exp(-2 * (chi - chi.mean())); C = len(o); f = lambda i, k: o[i][..., k].mean() - (q[i] * o[i][..., 0]).sum() / q[i].sum()
    al = np.arange(C); r = []
    for k in (2, 1): j = np.array([f(np.delete(al, i), k) for i in al]); r += [f(al, k), np.sqrt((C - 1) / C * ((j - j.mean())**2).sum())]
    return r
if __name__ == "__main__":
    for a in sys.argv[2:]:
        o = np.load(f"{fit.B}/direct_{a}.npz")["o"]; print(a, "samples", o[..., 0].size, "paired gain: gradient form %.2f +- %.2f, local energy %.2f +- %.2f" % tuple(paired(o, float(a.split("_")[0]) * 1e-3, float(sys.argv[1]) * 177)))
