"""Primal test: the floor claims  F(rho) = tr K rho - T S(c|A) >= -T ln lambda_max(Y)  for EVERY state rho of the cluster (that keeps the cluster's symmetry).
The state rho* = e^M / Z nearly minimises F, so a floor that is too high would show up here:  F(rho*) = -T [ln Z + tr rho_A (ln rho_A - L)]
must lie above the floor, and close to it.  Also F at neighbours of rho*: the same formula with other matrices L (each gives another state), and,
for the smaller clusters, F is evaluated directly from the state (K, entropies) instead of the short formula.
usage: python3 primal.py NAME ..."""
import math, sys
import numpy as np
import evaluate as ev


def blocks(R, nA):
    """Matrix on the middle sector of A -> one matrix per spin."""
    up = (nA + 1) // 2; st, pl = ev.coupled(nA, up), ev.path_list(nA)
    return {q: (lambda V: V @ R @ V.T)(np.array([st[p] for p in v])) for q, v in pl.items()}


for name in sys.argv[1:]:
    cert = ev.read(name); cert["Xop"] = [ev.Cached(X, len(R)) for X, (R, _) in zip(cert["X"], cert["overlaps"])]
    nA, n, T = len(cert["P"]) - len(cert["c"]), len(cert["P"]), cert["T"]; group = ev.symmetries(cert); rng = np.random.default_rng(5)
    for trial in range(3 if n <= 13 else 1):
        L = {q: x + (0 if trial == 0 else trial * .02) * (lambda m: (m + m.T) / 2)(rng.normal(size=x.shape)) for q, x in cert["L"].items()}
        own, R, top, ev_ = ev.floor(cert, group, ev.Cached(L, nA), None, None, True)
        if trial == 0: floor = own
        B = blocks(R, nA); lnZ = math.log(sum((q + 1) * np.trace(x) for q, x in B.items()))
        D = 0.
        for q, x in B.items():
            w, U = np.linalg.eigh(x); w = np.maximum(w, 1e-300) / math.exp(lnZ)
            D += (q + 1) * (float((w * np.log(w)).sum()) - float((U.T @ L[q] @ U).diagonal() @ w))
        F = -T * (lnZ + top + D)
        text = ""
        if n <= 11 and trial == 0:                     # direct: all sectors of the cluster
            tr = SC = 0.; Z = math.exp(lnZ)
            for up in range(n + 1):
                s, M = ev.exponent(cert, up, group, ev.Cached(L, nA)); _, M0 = ev.exponent(cert, up, group, None)
                e, V = np.linalg.eigh(M); p = np.exp(e - top) / Z
                tr += -T * float(((V * p) * (M0 @ V)).sum()); q_ = p[p > 0]; SC -= float((q_ * np.log(q_)).sum())
            SA = -sum((q + 1) * (lambda w: float((w * np.log(w)).sum()))(np.maximum(np.linalg.eigvalsh(x), 1e-300) / Z) for q, x in B.items())
            text = f"  direct: tr K rho {tr:.9f}, S(c|A) {SC - SA:.6f}, F {tr - T * (SC - SA):.9f}"
        print(f"{name} {'stored L' if trial == 0 else 'L with noise %.2f' % (trial * .02)}: F(rho*) = {F:.9f}  floor of this L {own:.9f}  F - (floor of the stored L) = {F - floor:.2e}{text}", flush=True)
        assert F > floor - 1e-10 and F > own - 1e-10
