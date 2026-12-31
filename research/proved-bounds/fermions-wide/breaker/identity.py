"""Referee's exact check of the operator identity behind the certificates (driver of expand.cpp; no code of the author is used here).

    python3 identity.py WORKDIR NAME ...     the pickles WORKDIR/NAME.pkl come from dump.py

Z, beta, alpha, lam are rounded to multiples of 2^-60 (that is the certificate that is checked; positivity has room for it), then everything is integer.
The last column of numbers is the first certificate with one entry of Z changed by one part in a million: the program must notice it.
Writes WORKDIR/identity.json: for each certificate the constant and the sum of |coefficients| that are left (both as fractions of 2^88)."""
import sys, pickle, json, itertools, subprocess, time, struct, os, re
import numpy as np
from common import *
W, names = sys.argv[1], sys.argv[2:]
t0 = time.time()
D = [pickle.load(open(f"{W}/{n}.pkl", "rb")) for n in names]
K = len(D) + 1
ref = D[0]["blocks"]
for d in D:
    assert len(d["blocks"]) == len(ref)
    for b, c in zip(d["blocks"], ref):
        assert b["polys"] == c["polys"] and (b["shifts"] == c["shifts"]).all() and (b["scale"] == 1).all() and b["one"] == c["one"], b["name"]
S = 2.0**60
def ints(x):
    y = np.rint(np.asarray(x, float) * S)
    assert abs(y).max() < 2**62
    return y.astype(np.int64)
f = open(f"{W}/in.bin", "wb")
i32 = lambda *v: f.write(np.array(v, np.int32).tobytes())
i64 = lambda *v: f.write(np.array(v, np.int64).tobytes())
def poly(p):
    i32(len(p))
    for a, u in p:
        assert int(a) == a
        i32(int(a), len(u))
        for o in u: i32(*[int(z) for z in o])
i32(K, len(ref))
broken = None
for ib, b in enumerate(ref):
    i32(len(b["polys"]))
    for p in b["polys"]: poly(p)
    i32(int(b["one"]))
    if b["one"]:
        m = ref[ib]["middle"] * 4096
        assert (m == np.rint(m)).all() and all((d["blocks"][ib]["middle"] * 4096 == m).all() for d in D)
        f.write(m.astype(np.int32).tobytes())
    else:
        assert all((d["blocks"][ib]["middle"] == 0).all() for d in D)
    mask = np.any([d["blocks"][ib]["full"] != 0 for d in D], axis=0)
    i, j, k = np.nonzero(mask)
    Z = np.stack([-ints(d["blocks"][ib]["full"][i, j, k]) for d in D] + [-ints(b["full"][i, j, k])], axis=1)
    if broken is None:
        w = np.array([kind == "w" for kind, _ in b["ops"]])          # two triangle operators, moved against each other
        e = np.nonzero((abs(b["full"][i, j, k]) > 1e-3) & w[i] & w[j] & (i != j) & (abs(b["shifts"][k]).sum(axis=1) > 0))[0][100]
        broken = (b["name"], int(i[e]), int(j[e]), b["shifts"][k[e]].tolist(), float(b["full"][i[e], j[e], k[e]]))
        Z[e, -1] += int(1e-6 * Z[e, -1])
    i64(len(i))
    rec = np.zeros(len(i), dtype=[("a", "<i4", 4), ("z", "<i8", K)])
    rec["a"] = np.stack([i, j, b["shifts"][k, 0], b["shifts"][k, 1]], axis=1); rec["z"] = Z
    f.write(rec.tobytes())
print("changed entry", broken, "operators in blocks", [(b["name"], len(b["polys"])) for b in ref], flush=True)
o = (0, 0)
D1 = D + [D[0]]
f2 = []                                                   # linear terms: (polynomial, shift, integers): the coefficient is integer * 2^(shift - 84)
f2.append((bond(o, (1, 0)) + bond(o, (0, 1)), 24, [1 << 60] * K))
f2.append((bond(o, (1, 1)) + bond(o, (1, -1)), 24, [int(ints(d["q"]["tp"])) for d in D1]))
for d in D1: assert d["q"]["U"] == int(d["q"]["U"]) and d["q"]["density"] * 8 == int(d["q"]["density"] * 8)
f2.append((dbl(o), 28, [int(d["q"]["U"]) << 56 for d in D1]))
def each(value, z, shift):                                # a constant that differs between certificates: value[k] * z[k]
    for v in sorted(set(value)):
        if v: f2.append(([(v, [])], shift, [x if w == v else 0 for w, x in zip(value, z)]))
lam = [ints(d["lam"]) for d in D1]
dens = [(1, [cr(o, UP), an(o, UP)]), (1, [cr(o, DN), an(o, DN)])]
f2.append((dens, 24, [-int(l[0]) for l in lam]))
each([int(d["q"]["density"] * 8) for d in D1], [int(l[0]) for l in lam], 21)
for ib, b in enumerate(ref):
    if not b["one"]: continue
    f2.append(([(1, [])], 24, [-int(ints(d["blocks"][ib]["alpha"])) for d in D1]))
    for j, p in enumerate(b["polys"]):
        be = [int(ints(d["blocks"][ib]["beta"][j])) for d in D1]
        f2.append((p, 24, [-2 * x for x in be]))
        each([int(d["blocks"][ib]["middle"][j] * 4096) for d in D1], [2 * x for x in be], 12)
# stationarity: X from its name (sites with numbers of creation and annihilation operators, ballot number)
table = {}
for k, d in enumerate(D1):
    for x, l in zip(d["X"], lam[k][1:]): table.setdefault(tuple(int(v) for v in x), [0] * K)[k] = int(l)
tol = 0; wide = 0
for x, l in table.items():
    X = product(x)
    near, diag, rep = parts(X)
    wide = max(wide, box(X, NEAR))
    f2.append((near, 24, [-z for z in l]))
    tp = [int(round(z * d["q"]["tp"])) for z, d in zip(l, D1)]        # rounded to 2^-60 again: paid for in tol
    if any(tp):
        f2.append((diag, 24, [-z for z in tp])); tol += len(diag) * 2.0**-60; wide = max(wide, box(X, DIAG))
    f2.append((rep, 24, [-z * int(d["q"]["U"]) for z, d in zip(l, D1)]))
assert wide <= 5, "a commutator needs a wider cell"
print("largest box of a stationarity operator and one bond:", wide)
i64(len(f2))
for p, sh, c in f2:
    poly(p); i32(sh)
    assert all(abs(x) < 2**63 for x in c), (sh, c)
    i64(*c)
def pairings(pts):
    if not pts: return [[]]
    return [[(pts[0], pts[i])] + a + b for i in range(1, len(pts), 2) for a in pairings(pts[1:i]) for b in pairings(pts[i + 1:])]
for q in range(6):
    B = pairings(list(range(2 * q)))
    N = np.zeros((len(B), 1 << 2 * q), int)
    for b, pr in enumerate(B):
        for pick in itertools.product((0, 1), repeat=q):       # 0: first spin up, second down (+1); 1: first down, second up (-1)
            N[b, sum((1 << i if z else 1 << j) for (i, j), z in zip(pr, pick))] = (-1)**sum(pick)
    bal = [((1 << 2 * q) - 1) ^ p for p in (ballots(2 * q) if q else [0])]     # bit 1 = down here
    M = N[:, bal]
    Mi = np.rint(np.linalg.inv(M)).astype(int)
    assert (M @ Mi == np.eye(len(B), dtype=int)).all() and len(B) == [1, 1, 2, 5, 14, 42][q]
    i32(len(B)); f.write(N.astype(np.int32).tobytes()); f.write(Mi.astype(np.int32).tobytes())
f.close()
print(f"{len(table)} stationarity operators, {len(f2)} linear terms, written after {time.time()-t0:.0f}s", flush=True)
r = subprocess.run([f"{W}/expand", f"{W}/in.bin"], check=True, capture_output=True, text=True)
print(r.stderr.strip()); print(r.stdout.strip())
res = {}
for l in r.stdout.splitlines():
    m = re.match(r"certificate (\d+) constant (-?\d+) left (\d+)", l)
    if not m: continue
    k = int(m[1]); d = D1[k]
    c, left = int(m[2]) / 2**88, int(m[3]) / 2**88
    name = names[k] if k < len(D) else "changed"
    res[name] = dict(constant=c, left=left, tol=tol, exact_constant=m[2], exact_left=m[3], mu=float(d["lam"][0]))
    print(f"{name:22s} constant {c:.12f} left {left:.3e} author's value {d['value']:.12f}  constant - left - tolerance - author's value = {c - left - tol - d['value']:+.2e}")
json.dump(res, open(f"{W}/identity.json", "w"), indent=1)
os.remove(f"{W}/in.bin")
print(f"time {time.time()-t0:.0f}s")
