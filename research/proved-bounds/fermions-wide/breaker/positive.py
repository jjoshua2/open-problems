"""Referee's check that Z(k) is positive on the momenta of every listed cell, and the lifts that must be paid where it is not.

    python3 positive.py WORKDIR CELLS.csv NAME ...

Z(k) = sum_r Z_ij(r) e^{ikr}. A cell is given by two periods T1, T2 (tilted cells too); k.T = 0 mod 2 pi, or pi for operators that change the particle
number by an odd amount across an antiperiodic side. At k = 0 the row (alpha, beta) of the identity is added to the block n0. Z(gk) = U Z(k) U' for the eight
point operations g (tested here on random momenta), so one momentum of every star is enough; the cell turned by 90 degrees is then included.
Lift: if the least eigenvalue on the cell is -d, the block costs at most d * sum_i |O_i - m_i|^2 per site (own operator norms below), + d for the identity.
Writes WORKDIR/NAME.low.json: least eigenvalue and cost for each block and cell."""
import sys, os, csv, re, json, math, pickle, time
import numpy as np
from fractions import Fraction as Fr

def periods(name):
    """(T1, T2, antiperiodic along T2, electrons of each spin, sites, U, t', doubled) of a Hubbard cell; open directions are doubled."""
    m = re.fullmatch(r"Hubbard/(?:square|rectangular-(\d+)x(\d+))_(\d+)_(PA|PO|P|O)_(\d+)_(-?[\d.]+)(?:_t12_(-?[\d.]+))?", name)
    if not m: return None
    V, bc, n, U, tp = int(m[3]), m[4], int(m[5]), float(m[6]), float(m[7] or 0)
    s = math.isqrt(V)
    if m[1]: a, b = int(m[1]), int(m[2]); assert a * b == V
    elif s * s == V: a = b = s
    else:
        h = math.isqrt(V // 2)
        if bc == "P" and 2 * h * h == V: return (h, h), (-h, h), False, n, V, U, tp, 1     # tilted by 45 degrees
        return None
    fa, fb = (2 if bc == "O" else 1), (2 if bc in ("O", "PO") else 1)
    return (a * fa, 0), (0, b * fb), bc == "PA", n, V, U, tp, fa * fb

def star(k):
    """The smallest of the eight images of a momentum (fractions of 2 pi)."""
    x, y = min(k[0] % 1, -k[0] % 1), min(k[1] % 1, -k[1] % 1)
    return min(x, y), max(x, y)

def momenta(T1, T2, anti, odd):
    h = Fr(1, 2) if anti and odd else Fr(0)
    if T1[1] == 0 == T2[0]:
        return {star((Fr(a, T1[0]), (b + h) / T2[1])) for a in range(T1[0]) for b in range(T2[1])}
    (a, b), N = T1, T1[0]**2 + T1[1]**2; assert T2 == (-b, a) and not anti      # k.T1 = m1, k.T2 = m2 (in turns)
    out = {(Fr((a * m1 - b * m2) % N, N), Fr((b * m1 + a * m2) % N, N)) for m1 in range(N) for m2 in range(N)}
    assert len(out) == N and all((x * a + y * b).denominator == 1 == (a * y - b * x).denominator for x, y in out)
    return {star(k) for k in out}

def norm(poly, mean):
    """Operator norm of O - m on the Fock space of its sites."""
    modes = sorted({o[:3] for _, u in poly for o in u}); N = 1 << len(modes); at = {m: i for i, m in enumerate(modes)}
    c = []
    for i in range(len(modes)):
        A = np.zeros((N, N))
        for s in range(N):
            if s >> i & 1: A[s ^ 1 << i, s] = (-1)**bin(s & ((1 << i) - 1)).count("1")
        c.append(A)
    M = -mean * np.eye(N)
    for a, u in poly:
        W = a * np.eye(N)
        for o in u: W = W @ (c[at[o[:3]]].T if o[3] else c[at[o[:3]]])
        M = M + W
    return np.linalg.norm(M, 2)

if __name__ == "__main__":
    W, cells, names = sys.argv[1], sys.argv[2], sys.argv[3:]
    shapes = {}
    for r in csv.DictReader(open(cells)):
        p = periods(r["instance"])
        if p and (min(max(map(abs, p[0])), max(map(abs, p[1]))) >= 5): shapes[p[:3]] = shapes.get(p[:3], 0) + 1
    if ((5, 5), (-5, 5), False) in shapes: shapes[(7, 1), (-1, 7), False] = 1             # 50 = 5^2 + 5^2 = 7^2 + 1: both shapes
    K = {odd: {s: momenta(*s, odd) for s in shapes} for odd in (False, True)}
    for s in shapes: assert all(len(K[o][s]) for o in K)
    print(len(shapes), "shapes of cells (sides of at least 5):", sorted((s[0], s[1], "PA" if s[2] else "P") for s in shapes))
    print("stars of momenta: even", len(set().union(*K[False].values())), "odd", len(set().union(*K[True].values())), flush=True)
    rng = np.random.default_rng(1)
    for name in names:
        t0 = time.time(); D = pickle.load(open(f"{W}/{name}.pkl", "rb")); out = {}
        old = json.load(open(f"{W}/{name}.low.json")) if os.path.exists(f"{W}/{name}.low.json") else {}        # shapes that were done before
        for b in D["blocks"]:
            sh, full = b["shifts"], b["full"]
            back = np.array([np.nonzero((sh == -r).all(axis=1))[0][0] for r in sh])
            assert (full == full[:, :, back].transpose(1, 0, 2)).all()                 # hermitian: Z_ij(r) = Z_ji(-r) exactly
            def Z(k):
                M = full @ np.exp(2j * np.pi * (sh[:, 0] * float(k[0]) + sh[:, 1] * float(k[1])))
                if b["one"] and k == (0, 0):
                    M = np.block([[np.array([[b["alpha"]]]), b["beta"][None]], [b["beta"][:, None], M]])
                return (M + M.conj().T) / 2
            k = rng.random(2); e0 = np.linalg.eigvalsh(Z(tuple(k))); err = 0
            for kk in ((-k[0], k[1]), (k[0], -k[1]), (k[1], k[0]), (-k[1], k[0]), (k[1], -k[0]), (-k[0], -k[1]), (-k[1], -k[0])): err = max(err, abs(np.linalg.eigvalsh(Z(kk)) - e0).max())
            assert err < 1e-12, err
            low = {}; have = {(tuple(c[0]), tuple(c[1]), c[2]): c[3] for c in old.get(b["name"], {}).get("cells", [])}; new = [s for s in shapes if s not in have]
            for k in sorted(set().union(*[K[b["odd"]][s] for s in new])):
                M = Z(k)
                try:                                            # quick test: Z(k) - 1e-9 has a Cholesky factor (rounding errors are below 1e-10)
                    np.linalg.cholesky(M - 1e-9 * np.eye(len(M))); low[k] = 5e-10
                except np.linalg.LinAlgError: low[k] = float(np.linalg.eigvalsh(M)[0]) - 1e-11
            cost = sum(norm(p, m)**2 for p, m in zip(b["polys"], b["middle"])) + b["one"]
            out[b["name"]] = dict(cost=cost, cells=[[s[0], s[1], s[2], have[s] if s in have else min(low[k] for k in K[b["odd"]][s])] for s in shapes])
            if not new: continue
            bad = sum(v < 0 for v in low.values())
            print(f"{name} {b['name']:3s} {len(low)} stars, symmetry of the spectrum {err:.0e}, least eigenvalue {min(low.values()):.2e} at {tuple(map(str, min(low, key=low.get)))}, negative at {bad} (5e-10: Cholesky with a margin of 1e-9); largest {np.linalg.eigvalsh(Z((0.1, 0.2)))[-1]:.2f}, cost {cost:.3f}", flush=True)
        json.dump(out, open(f"{W}/{name}.low.json", "w"))
        if not all(out[b["name"]]["cells"] for b in D["blocks"]): raise SystemExit("no cells")
        lost = [sum(max(0.0, -[c for c in b["cells"] if (tuple(c[0]), tuple(c[1]), c[2]) == s][0][3]) * b["cost"] for b in out.values()) for s in shapes]
        print(f"{name}: lifts on {sum(x > 0 for x in lost)} of {len(shapes)} shapes, largest {max(lost):.2e}; time {time.time()-t0:.0f}s", flush=True)
