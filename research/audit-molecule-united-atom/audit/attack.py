"""Try to break the method numerically. Diagnostics only: nothing here is part of a proof.

Usage: attack.py PACKAGE_DIR ATOMIC_BUNDLE_DIR
"""
import copy, json, sys
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
from scipy.special import eval_genlaguerre, gammaln, roots_genlaguerre
from audit_atoms import atomic_floor, one_body, witnesses

package, bundle = map(Path, sys.argv[1:3])
rng = np.random.default_rng(20261225)
W = {}
for a, b in witnesses(package, bundle):
    W[b["Z"], b["N"], tuple(b["spin"])] = b

# 1. sum 1/r_ij >= sum V(r_i) + C at every configuration: minimise the difference
def gap_and_grad(x, terms, C, N):
    X = x.reshape(N, 3)
    d = X[:, None] - X[None]
    r2 = (d**2).sum(-1); np.fill_diagonal(r2, 1)
    r2 = np.maximum(r2, 1e-24)
    inv = 1 / np.sqrt(r2); np.fill_diagonal(inv, 0)
    g = -(d * inv[..., None] ** 3).sum(1)
    r = np.maximum(np.sqrt((X**2).sum(1)), 1e-12)
    v = dv = 0
    for t, p, c in terms:
        e = c * np.exp(-t * r)
        v = v + e * r**p
        dv = dv + e * (p * r ** max(p - 1, 0) * (p > 0) - t * r**p)
    return inv.sum() / 2 - v.sum() - C, (g - (dv / r)[:, None] * X).ravel()

print("1. smallest found value of  sum 1/r_ij - sum V - C  (must be >= 0), and lowest V(r)")
r = np.concatenate([np.linspace(0, 20, 20001), np.geomspace(20, 1e4, 500)])
for (Z, N, spin), b in W.items():
    V, C = one_body(b)
    terms = [(float(t), p, float(c)) for (t, p), c in V.items()]
    low = np.inf
    for s in np.geomspace(0.02, 30, 24):
        for _ in range(4):
            x = rng.normal(size=(N, 3)) * s * rng.exponential(size=(N, 1))
            m = minimize(gap_and_grad, x.ravel(), (terms, float(C), N), jac=True, method="L-BFGS-B", options=dict(maxiter=400))
            low = min(low, m.fun)
    vmin = min(sum(c * r**p * np.exp(-t * r) for t, p, c in terms))
    print(f"   Z={Z:2} N={N:2} {b['method']:8} {low:10.4f}   {vmin:.1e}", flush=True)
    assert low > 0 and vmin > -1e-9

# 2. certified radial levels against converged numerical ones (Sturmian basis, 60 functions)
print("2. smallest (true level - certified level), all 10 levels of each sector")
def levels(Z, l, terms, n=60):
    b = Z / 2.5
    x, w = roots_genlaguerre(180, 2 * l)   # weight x^(2l) so that u^2/x^2 is still integrated exactly
    w = w * x**2
    f = np.array([np.exp(0.5 * (gammaln(k + 1) - gammaln(k + 2 * l + 3))) * eval_genlaguerre(k, 2 * l + 2, x) for k in range(n)])
    # u = x^(l+1) e^(-x/2) L_k, x = 2 b r;  T by exact matrix form through derivatives
    L = eval_genlaguerre
    df = np.array([np.exp(0.5 * (gammaln(k + 1) - gammaln(k + 2 * l + 3))) * (-L(k - 1, 2 * l + 3, x) if k else 0 * x) for k in range(n)])
    du = (l + 1) / x * f - f / 2 + df
    rr = x / (2 * b)
    S = (f * w) @ f.T
    T = 0.5 * (2 * b) ** 2 * ((du * w) @ du.T + l * (l + 1) * (f * w / x**2) @ f.T)
    pot = -Z / rr + sum(c * rr**p * np.exp(-t * rr) for t, p, c in terms)
    return eigh(T + (f * w * pot) @ f.T, S, eigvals_only=True)
for l in range(4):
    assert np.allclose(levels(10, l, [])[:3], [-50 / (l + 1 + j) ** 2 for j in range(3)], rtol=1e-7)
for (Z, N, spin), b in W.items():
    terms = [(float(t), p, float(c)) for (t, p), c in one_body(b)[0].items()]
    worst = min((levels(Z, l, terms)[j] - float(Q(x)), l, j) for l, j, x, _ in b["levels"])
    print(f"   Z={Z:2} N={N:2} {b['method']:8} {worst[0]:.2e}  at l={worst[1]} j={worst[2]}")
    assert worst[0] > 0

# 3. the weighted-sum identity for the potential, on real molecules at random electron positions
print("3. largest relative error of the potential identity over all molecules")
el = {s: i + 1 for i, s in enumerate("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar".split())}
worst = 0
for m in json.load(open(package / "molecule_raw_params.json")):
    p = json.loads(m["raw_params"])
    z = np.array([el[g["el"]] for g in p["geometry"]], float); R = np.array([g["r"] for g in p["geometry"]], float)
    N = p["N_up"] + p["N_dn"]; x = R[rng.integers(len(z), size=N)] + rng.normal(size=(N, 3)) * rng.exponential(size=(N, 1))
    ee = sum(1 / np.linalg.norm(x[i] - x[j]) for i in range(N) for j in range(i))
    direct = ee - sum(z[A] / np.linalg.norm(x[i] - R[A]) for i in range(N) for A in range(len(z)))
    y = [x - R[A] for A in range(len(z))]       # the translated electrons seen by the atom at the origin
    atom = lambda y: sum(1 / np.linalg.norm(y[i] - y[j]) for i in range(N) for j in range(i)) - z.sum() * sum(1 / np.linalg.norm(q) for q in y)
    worst = max(worst, abs(sum(z[A] / z.sum() * atom(y[A]) for A in range(len(z))) - direct) / abs(direct))
print("  ", worst); assert worst < 1e-12

# 4. does the checker refuse wrong witnesses?
print("4. corrupted witnesses")
base = W[14, 14, (7, 7)]; ang = W[18, 18, (9, 9)]
def refuse(name, b, change):
    b = copy.deepcopy(b); good = atomic_floor(b)[0]; change(b)
    try:
        v, _ = atomic_floor(b); ok = v <= good
        print("  ", name, "-> accepted, floor", "not higher" if ok else "HIGHER"); assert ok
    except AssertionError as e:
        print("  ", name, "-> refused")
def lift(i, eps):
    def f(b): b["levels"][i][2] = str(Q(b["levels"][i][2]) + eps)
    return f
for i in range(10):
    refuse(f"level {i} raised by 2%", base, lift(i, -Q(base['levels'][i][2]) / 50))
refuse("smaller q than 1/2", base, lambda b: b.update(q="1/4"))
refuse("overweight interval", ang, lambda b: b["angular_nodes"][1].__setitem__(0, str(Q(b["angular_nodes"][1][0]) * 2)))
refuse("moved node", ang, lambda b: b["angular_nodes"][1].__setitem__(1, "1"))
refuse("wrong electron count", base, lambda b: b.update(N=13))
