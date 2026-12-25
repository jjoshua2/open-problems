"""Is the local moment rule more than smoothness? The same states with M_i = c <M>_nn (constant c), c n_i <M>_nn, and the rule; each with one number fitted on our 6x16 and 6x32 period-8, U = 8 states only."""
import sys, glob, numpy as np, molecular as mo, published as pu
from scipy.optimize import minimize_scalar
S = {f.split("/")[-1][:-4]: (*mo.data(f)[:3], False) for f in sys.argv[1:]}
for data, st in ((pu.DATA, False), (pu.SITE, True)):
    for k, (d, m) in data.items(): S[k] = (1 - np.array(d), pu.dbl(np.array(d)), np.array(m), st)
def nb(m, st): b = np.concatenate([[-m[1] if st else -m[0]], m, [m[-2] if st else m[-1]]]); return (2 * m + b[:-2] + b[2:]) / 4
F = {"c<M>": lambda n, D, m, st, c: c * nb(m, st), "c n<M>": lambda n, D, m, st, c: c * n * nb(m, st), "tanh rule": lambda n, D, m, st, c: mo.local(n, D, m, c, st), "tanh, no n": lambda n, D, m, st, c: (n - 2 * D) / 2 * np.tanh(c * nb(m, st) / (n - 2 * D).mean())}
fit = ["a16_ext", "b32_all"]; print(f"{'':12s}", *[f"{k:>10s}" for k in F]); C = {k: minimize_scalar(lambda c: sum(mo.rel(f(*S[q], c), S[q][2]) ** 2 for q in fit), bounds=(.5, 5), method="bounded").x for k, f in F.items()}
for q in S: print(f"{q:12s}", *[f"{mo.rel(F[k](*S[q], C[k]), S[q][2]):10.3f}" for k in F], " fitted here" if q in fit else "")
print("numbers", {k: round(v, 3) for k, v in C.items()}); print("mean, unseen", *[np.mean([mo.rel(F[k](*S[q], C[k]), S[q][2]) for q in S if q not in fit]).round(4) for k in F])
