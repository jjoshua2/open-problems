"""Turns a certificate of the 8 x 8 cell (stronger operator set) into numbers X_ij(r), lam_e for mine.cpp.

    python3 export2.py <copy of newsq2> <L> <J2,J2,..> <output stem> [entry|kind]     (the last word spoils one number on purpose)

The author's replay is run on the copy (unpack, repair, restore, prove). Taken as data: operators, scales, bases W, matrices Z,
momentum labels, star sizes, multipliers of the ORIGINAL equalities. Redone here: positivity of conj(W) Z W^T, phases, the sum over momenta."""
import struct
import sys
sys.dont_write_bytecode = True
from fractions import Fraction
import numpy as np
folder, L, value, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
values = value.split(",")
mutate = sys.argv[5] if len(sys.argv) > 5 else ""
sys.path.insert(0, folder)
import certify, proof, relax, solve
from reduce import restore
for value in values:
    P = certify.problem("square", L, value)
    S = solve.Solver(P)
    Z, lam = certify.unpack(f"{folder}/certificates/{certify.name('square', L, value)}.npz", P)
    print("stored matrices: largest entry %.3g" % max(abs(z).max() for Zb in Z for z in Zb), flush=True)
    _, Z, lam = S.repair(Z, lam)
    del S
    lam = restore(P, lam)
    low, parts = proof.prove(P, Z, lam)
    print(f"square{L} J2 = {value}: author's floor {certify.down(low)} ({low!r})", parts, flush=True)
    T = certify.tables("square", L)
    v = Fraction(value); unit = v.denominator; J = [unit, int(v * unit)]
    # rows of the equalities that the author keeps (those whose moments all occur): labels only
    row = np.concatenate([r for (r, _, _), j in zip(T.rest, J) if j]); key = np.concatenate([k for (_, k, _), j in zip(T.rest, J) if j])
    ids = np.setdiff1d(np.unique(row), np.unique(row[~np.isin(key, T.keys)]))
    assert len(ids) == len(lam) == P.B.shape[0]
    eqs = relax.stationary(P.lat, P.lat.distances(), 9, 5)
    rng = np.random.default_rng(0)
    f = open(out + certify.name("", "", value) + ".bin", "wb")
    I = lambda *v: f.write(struct.pack("<%di" % len(v), *map(int, v)))
    point = lambda s: (int(s) // L, int(s) % L)
    def sites(t, s):
        I(t, len(s), *[c for q in s for c in point(q)])
    I(0, *J); f.write(struct.pack("<d", 1 / (4 * unit))); I(len(P.blocks))
    entry = np.dtype([("i", "<i4"), ("j", "<i4"), ("x", "<i4"), ("y", "<i4"), ("w", "<f8")])
    r = np.array([point(s) for s in range(L * L)])
    for q, b in enumerate(P.blocks):
        n = b.n; X = np.zeros((n, n, L * L)); least = 9; stars = 0
        for z, k, star, W in zip(Z[q], b.k, b.star, b.real):
            W = W.toarray(); z = (z + z.T) / 2
            F = W.conj() @ z @ W.T
            least = min(least, np.linalg.eigvalsh(F)[0]); assert star > 0; stars += star
            kv = np.array(P.lat.cells[k])
            X += (F[:, :, None] * np.exp(2j * np.pi * ((r @ kv) % L) / L)).real * star / L**2
        assert stars == L * L
        X *= (b.scale[:, None] * b.scale)[:, :, None]
        if mutate == "entry" and q == 0:
            X[2, 5, 3] *= 1.01; X[5, 2] = X[2, 5][[(-a % L) * L + (-c % L) for a, c in r]]
        if mutate == "kind" and b.kind:
            X *= 1.0001
        sym = abs(X - X.transpose(1, 0, 2)[:, :, [(-a % L) * L + (-c % L) for a, c in r]]).max()
        print("block", q, "kind", b.kind, "operators", n, {int(t): sum(1 for u, _ in b.ops if u == t) for t in {t for t, _ in b.ops}},
              "momenta", len(b.k), "least eigenvalue of Z (in the original basis) %.2e" % least, "asymmetry %.1e" % sym, flush=True)
        I(b.kind, n)
        for t, s in b.ops: sites(t, s)
        I(0)
        i, j, s = np.nonzero(X * (np.arange(n)[:, None] <= np.arange(n))[:, :, None])
        e = np.zeros(len(i), dtype=entry); e["i"], e["j"], e["x"], e["y"] = i, j, r[s, 0], r[s, 1]
        e["w"] = X[i, j, s] * np.where(i == j, 1, 2)
        f.write(struct.pack("<q", len(e))); f.write(e.tobytes())
    f.write(struct.pack("<d", 0.0)); I(len(ids))
    for l, i in zip(lam, ids):
        s = eqs[i]; sites(8 if len(s) == 5 else 5, s); f.write(struct.pack("<d", l))
    f.close()
    print("written", len(ids), "equalities", flush=True)
