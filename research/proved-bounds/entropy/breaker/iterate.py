"""A floor rebuilt from the cluster, its bonds and X alone: L is found by my own iteration from L = 0 (the stored L is never read).
  L <- ln tr_c exp(-K/T + L), with Anderson mixing; every L on the way gives a valid floor -T ln lambda_max(Y(L)).
With --X 0 the overlap terms are left out as well (then nothing but cluster and bonds is used).
The last third of the steps is plain (no mixing), which settles the entries of L where rho_A is tiny; those decide lambda_max.
usage: python3 iterate.py NAME STEPS [--X 0] [--T value]"""
import math, sys, time
import numpy as np
import evaluate as ev

name, steps = sys.argv[1], int(sys.argv[2])
cert = ev.read(name); stored, cert["L"] = cert["L"], None
if "--T" in sys.argv: cert["T"] = float(sys.argv[sys.argv.index("--T") + 1])
cert["Xop"] = [ev.Cached(X, len(R)) for X, (R, _) in zip(cert["X"], cert["overlaps"])]
coef = [0.] * len(cert["X"]) if "--X" in sys.argv else None
group = ev.symmetries(cert); T = cert["T"]
nA = len(cert["P"]) - len(cert["c"]); upA = (nA + 1) // 2
st, pl = ev.coupled(nA, upA), ev.path_list(nA)
V = {q: np.array([st[p] for p in v]) for q, v in pl.items()}
spins = lambda M: {q: v @ M @ v.T for q, v in V.items()}          # sector matrix -> one matrix per total spin
full = lambda X: sum(v.T @ X[q] @ v for q, v in V.items())
L = {q: np.zeros((len(v), len(v))) for q, v in pl.items()}
hist, best, t = [], -9., time.time()
for k in range(steps):
    v, R, top, ev_Y = ev.floor(cert, group, ev.Cached(L, nA), coef, None, True)
    best = max(best, v)
    e, U = np.linalg.eigh(R); Z = None
    new = spins((U * np.log(np.maximum(e, 1e-13 * e[-1]))) @ U.T)
    # normalise with the full trace: sum (2S+1) tr over all spins
    z = sum((q + 1) * np.exp(np.linalg.eigvalsh(x)).sum() for q, x in new.items()); new = {q: x - math.log(z) * np.eye(len(x)) for q, x in new.items()}
    F = {q: new[q] - L[q] for q in L}
    # weights: errors count where rho_A is large
    W = {q: None for q in L}
    rho = {q: np.linalg.eigh(x) for q, x in new.items()}
    if k < 6: W0 = {q: ((q + 1) ** .25 * (u * np.exp(w / 4)) @ u.T) for q, (w, u) in rho.items()}; hist = [(a, b, None) for a, b, _ in hist]
    vec = lambda D: np.concatenate([(W0[q] @ D[q] @ W0[q]).ravel() for q in D])
    hist.append((L, F, None)); hist = [(a, b, vec(b) if c is None else c) for a, b, c in hist][-10:]
    r = float(np.linalg.norm(hist[-1][2]))
    print(f"  step {k + 1:3d}  floor {v:.8f}  best {best:.8f}  residual {r:.2e}  ({time.time() - t:.0f} s)", flush=True)
    G = np.array([[a[2] @ b[2] for a in hist] for b in hist]); G += 1e-10 * np.trace(G) / len(G) * np.eye(len(G))
    co = np.linalg.solve(G, np.ones(len(G))); co /= co.sum()
    if abs(co).max() > 20 or k >= 2 * steps // 3: hist = hist[-1:]; co = np.ones(1)
    L = {q: sum(x * (h[0][q] + h[1][q]) for x, h in zip(co, hist)) for q in L}
    L = {q: (x + x.T) / 2 for q, x in L.items()}
print(f"{name}: best floor from my own L {best:.8f}, T {T:.6f}, overlap terms {'left out' if coef else 'read from the file'}")
