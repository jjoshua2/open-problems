"""Dumps stored certificate data (operators as word lists, Z entries, multipliers) of one certificate to a pickle, for the independent programs.
Uses the author's relax.py only to rebuild the operator list and to unpack the stored vector z into Z_ij(r)."""
import sys, pickle, time
import relax, certify, proof
import numpy as np
name = sys.argv[1]
t = time.time()
q, P, z, lam = certify.load(name)
C = proof.Certificate(q, P, z, lam)
out = dict(q=q, lam=np.array(lam), value=C.value, cost=C.cost, blocks=[], names=P.words.names(), B=P.B.tocsr(), c=np.asarray(P.c).ravel())
for a, b in enumerate(P.blocks):
    d = dict(name=b.name, dag=b.dag, odd=b.odd, one=b.one, ops=b.ops, polys=b.polys, shifts=b.shifts, full=C.full[a], scale=b.scale, middle=b.middle,
             star0=b.star[0], boxes=b.boxes, large=b.large)
    if b.one:
        d["alpha"] = z[a][b.kept] * b.star[0]
        d["beta"] = z[a][b.kept + 1:]
    out["blocks"].append(d)
    print(b.name, b.n, b.kept, len(b.shifts), "max|Z|", abs(C.full[a]).max(), flush=True)
r = P.c - P.moments([b.count * x for b, x in zip(P.blocks, z)]) - P.B.T @ lam
out["r"] = np.asarray(r).ravel()
print("value", C.value, "r0", r[0], "sum|r|", abs(r[1:]).sum(), "moments", len(r), "cost", C.cost, "time", time.time() - t)
# which operator X belongs to which stationarity multiplier: recompute the rows and match them
from relax import KINDS, exact, shapes, commutator
one, near = [((0, 0),)], shapes(2, 1)
close1 = near + [s for s in shapes(2, 2) if s not in near]
width = lambda s: max(max(a[i] for a in s) - min(a[i] for a in s) + 1 for i in (0, 1))
two = one + [s for s in shapes(2, q["pairs"]) if width(s) <= q["even"][0]]
make = lambda sets, *kinds: [o for s in sets for kind in kinds for o in exact(s, [kind])]
names_ops = make(two, "E") + make(one + close1 + shapes(3, 2), "PP", "TT")
cand = [KINDS[k](*s) for k, s in names_ops]
known = P.B.shape[1]
rows = []
for X in cand:
    v = np.zeros(known + 200000)
    for part in range(3):
        if P.couplings[part]:
            r_, k_, x_ = P.words.mean([commutator(X, part)])
            np.add.at(v, k_, x_ * P.couplings[part])
    rows.append(v)
B = P.B.toarray()
out["X"], out["Xname"] = [], []
for a in range(1, B.shape[0]):
    hit = [i for i, v in enumerate(rows) if abs(v[:known] - B[a]).max() < 1e-12 and abs(v[known:]).max() < 1e-12]
    assert hit, "no operator found for row %d" % a
    out["X"].append(cand[hit[0]]); out["Xname"].append(names_ops[hit[0]])
print("stationarity operators", out["Xname"], "multipliers", lam[1:])
pickle.dump(out, open(f"/tmp/brk_c/{name}.pkl", "wb"))
