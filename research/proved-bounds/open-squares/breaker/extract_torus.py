"""Same as extract.py for the periodic squares of ../../squares (run on a scratch COPY): python3 extract_torus.py COPY L J2 OUT"""
import os, pickle, sys, time
sys.path.insert(0, sys.argv[1])
import certify, solve, proof
import numpy as np

L, value, out = int(sys.argv[2]), sys.argv[3], sys.argv[4]
t0 = time.time()
P = certify.problem("square", L, value, log=lambda *a, **k: None)
S = solve.Solver(P)
Z, lam = certify.unpack(os.path.join(certify.HERE, "certificates", certify.name("square", L, value) + ".npz"), P)
import relax
eqs = relax.stationary(P.lat, P.lat.distances(), 9, 5)
low, Zr, lr = S.repair(Z, lam)
bound, parts = proof.prove(P, Zr, lr)
Zm, lm = Z, lam                         # the exact matching step at the head of Solver.repair, without the lift
for _ in range(2):
    r = solve.floor(P, Zm, lm)[1]
    y, nu = S.solve(r[1:], np.zeros(S.e))
    Zm = [[a + b for a, b in zip(x, s)] for x, s in zip(Zm, P.blocks_of(np.concatenate([[0.0], y])))]
    lm = lm + nu * S.eq_scale
assert np.array_equal(lm, lr)
r = solve.floor(P, Zm, lm)[1]
left = lambda Z: solve.floor(P, Z, lm)[1]
points = [tuple(int(x) for x in cell) for cell in P.lat.cells]
assert P.lat.nb == 1 and all(P.lat.trans[i][0] == i for i in range(P.lat.n))
data = dict(kind="torus", size=f"{L}x{L}", J2=value, unit=P.unit, points=points, trans=P.lat.trans, group=P.lat.group, bonds=P.lat.bonds,
            claimed=bound, parts=parts, r0_matched=float(r[0]), r_matched=float(abs(r[1:]).max()), pay_matched=float((P.most[1:] * abs(r[1:])).sum()),
            free_matched=[], r0_final=float(left(Zr)[0]), equalities=[eqs[i] for i in P.eq_rows], lam=lr,
            blocks=[dict(kind=b.kind, ops=b.ops, scale=b.scale, phase=b.phase, at=list(range(len(b.k))), star=b.star, W=[w.toarray() for w in b.real], Zm=zm, Zr=zr, free=0)
                    for b, zm, zr in zip(P.blocks, Zm, Zr)])
pickle.dump(data, open(out, "wb"), protocol=4)
print("torus", L, value, "claimed", bound, {k: float(v) for k, v in parts.items()}, "matched value", r[0], "largest coefficient left", data["r_matched"], "to pay", data["pay_matched"],
      "equalities", len(lr), "of", len(eqs), "operators", [b.n for b in P.blocks], "momenta", len(P.blocks[0].k), round(time.time() - t0), "s", flush=True)
