"""Runs the author's own replay (on a scratch COPY of the folder) and writes the certificate as plain data for verify.py.

    python3 extract.py /tmp/brk_b/open-squares square 8x8 4/5 /tmp/brk_b/square8x8_4-5.pkl

Nothing is checked here. Saved: operators (type, sites), scales, translations, phases, bases W, matrices Z (after the exact
matching step, and after the final lift), multipliers with the operators of the stationarity conditions, claimed numbers.
"""
import pickle, sys, time
sys.path.insert(0, sys.argv[1])
from fractions import Fraction
import certify, relax, solve, proof
import numpy as np
from reduce import restore

kind, size, value, out = sys.argv[2:6]
t0 = time.time()
P = certify.problem(kind, size, value)
S = solve.Solver(P)
Z, lam = certify.unpack(certify.path(kind, size, value), P)
Zm, lm = Z, lam
for _ in range(2):
    Zm, lm = S.match(Zm, lm)
low, Zr, lr = S.repair(Z, lam)
assert np.array_equal(lr, lm)
lam0 = restore(P, lm)                       # P is the original problem from here on
bound, parts = proof.prove(P, Zr, lam0)
_, r_m, sums_m = solve.floor(P, Zm, lam0)
_, r_r, _ = solve.floor(P, Zr, lam0)
free_m = [float(m @ abs(x)) for m, x in zip(P.free_most, P.join(sums_m))]
T = certify.tables(kind, size)
choice = {**dict(odd=9, fives=5), **{k: v for k, v in certify.CHOICE.get(kind + size, certify.CHOICE[kind]).items() if k in ("odd", "fives")}}
eqs = relax.stationary(P.lat, P.lat.dist, choice["odd"], choice["fives"])
integer = [int(c * P.unit) for c in (Fraction(1), Fraction(value))]
row = np.concatenate([r for (r, _, _), j in zip(T.rest, integer) if j])
key = np.concatenate([k for (_, k, _), j in zip(T.rest, integer) if j])
known = np.isin(key, T.keys)
ids = np.unique(row[~np.isin(row, np.unique(row[~known]))])
assert len(ids) == P.B.shape[0] == len(lam0)
data = dict(kind=kind, size=size, J2=value, unit=P.unit, points=P.lat.points, trans=P.lat.trans, group=P.lat.group,
            bonds=P.lat.bonds, claimed=bound, parts=parts, r0_matched=float(r_m[0]), r_matched=float(abs(r_m[1:]).max()),
            pay_matched=float((P.most[1:] * abs(r_m[1:])).sum()), free_matched=free_m, r0_final=float(r_r[0]),
            equalities=[eqs[i] for i in ids], lam=lam0,
            blocks=[dict(kind=b.kind, ops=b.ops, scale=b.scale, phase=b.phase, at=b.at, star=b.star, W=[w.toarray() for w in b.real],
                         Zm=zm, Zr=zr, free=int(b.free.sum())) for b, zm, zr in zip(P.blocks, Zm, Zr)])
pickle.dump(data, open(out, "wb"), protocol=4)
print(kind, size, value, "claimed", bound, {k: float(v) for k, v in parts.items()}, "matched value", r_m[0], "largest coefficient left", data["r_matched"],
      "to pay", data["pay_matched"], free_m, "equalities", len(ids), "of", len(eqs), "operators", [b.n for b in P.blocks],
      "free", [int(b.free.sum()) for b in P.blocks], round(time.time() - t0), "s", flush=True)
