"""As evaluate.py, but quicker for 15 sites: the exponent M is built on the spin configurations of ONE sector (smallest |Sz|), turned into blocks of
total spin with my own Clebsch-Gordan states, and diagonalised there.  That M really is rotation invariant is tested: V M V^T must have no
elements between different spins.  The partial trace over c is taken on configurations (not with the path formula).
usage: python3 evaluate15.py NAME [L.pkl]"""
import gc, math, sys, time
import numpy as np, scipy.linalg as sl
import evaluate as ev
t0 = time.time(); say = lambda *a: print(f"  [{time.time() - t0:5.0f} s]", *a, flush=True)
name = sys.argv[1]; cert = ev.read(name)
P, c, T = cert["P"], cert["c"], cert["T"]; n, nA = len(P), len(P) - len(c)
cert["Xop"] = [ev.Cached(X, len(R)) for X, (R, _) in zip(cert["X"], cert["overlaps"])]
L = ev.Cached(cert["L"], nA); group = ev.symmetries(cert); up0 = (n + 1) // 2
s, M = ev.exponent(cert, up0, group, L); say(f"{name}: sector up = {up0}, {len(M)} states, {len(group)} cluster symmetries, asymmetry {np.abs(M - M.T).max():.1e}")
for x in cert["Xop"]: x.m.clear()
L.m = {u: m for u, m in L.m.items() if u == (nA + 1) // 2}; gc.collect()
pl = ev.path_list(n)
V = {}
st = ev.coupled(n, up0)
for q in pl:
    V[q] = np.array([st.pop(p) for p in pl[q]]) if q >= abs(2 * up0 - n) else None
del st; ev._cg.pop((n, up0), None); gc.collect()
spec, off, orth = {}, 0., 0.
keys = list(pl)
for q in keys:
    VM = V[q] @ M
    B = VM @ V[q].T
    off = max(off, float(np.linalg.norm(VM - B @ V[q])))          # what M does outside the block
    orth = max(orth, float(np.abs(V[q] @ V[q].T - np.eye(len(B))).max()))
    spec[q] = sl.eigh((B + B.T) / 2, driver="evd", check_finite=False); del VM, B
    say(f"2S = {q}: {len(spec[q][0])} states, top {spec[q][0][-1]:.9f}")
say(f"largest part of M outside the spin blocks {off:.1e}, orthonormality {orth:.1e}"); assert off < 1e-9; del M; gc.collect()
top = max(e[-1] for e, _ in spec.values())
As, cs = [i for i, p in enumerate(P) if p not in c], [P.index(p) for p in c]
upA = (nA + 1) // 2; cA, _ = ev.configs(nA, upA); R = np.zeros((len(cA),) * 2)
base = np.zeros(len(cA), np.int64)
for k, a in enumerate(As): base |= (cA >> k & 1) << a
need = {}
for b in range(1 << len(cs)):
    full = base.copy()
    for k, a in enumerate(cs): full |= (b >> k & 1) << a
    up = upA + bin(b).count("1"); need.setdefault(max(up, n - up), []).append(full if 2 * up >= n else full ^ ((1 << n) - 1))
for up, lists in sorted(need.items()):
    if up != up0:
        V.clear(); gc.collect(); st = ev.coupled(n, up)
        for q in pl: V[q] = np.array([st.pop(p) for p in pl[q]]) if q >= abs(2 * up - n) else None
        del st; ev._cg.pop((n, up), None)
    inv = ev.configs(n, up)[1]
    for full in lists:
        for q, (e, W) in spec.items():
            if V[q] is None: continue
            f = V[q][:, inv[full]].T @ (W * np.exp((e - top) / 2)); R += f @ f.T
say("partial trace done"); V.clear(); ev._cg.clear(); gc.collect()
l, U = sl.eigh(L(upA), driver="evd", check_finite=False)
d = (l[:, None] - l[None]) / 2
with np.errstate(invalid="ignore", divide="ignore"): ker = np.where(np.abs(d) < 1e-7, 1., d / np.sinh(d))
Y = (U.T @ R @ U) * ker * np.exp(-(l[:, None] + l[None]) / 2)
w = np.linalg.eigvalsh((Y + Y.T) / 2)
import resource
say(f"{name}: floor by my own evaluation {-T * (math.log(w[-1]) + top):.10f}   (L from {l[0]:.2f} to {l[-1]:.2f}; peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB)")
