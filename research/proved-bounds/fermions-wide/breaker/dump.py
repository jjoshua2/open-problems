"""Dumps one stored certificate (operator word lists, Z_ij(r), multipliers, stationarity operators as names) to a pickle for the referee's programs.
The author's relax.py is used only to rebuild the operator list and to unpack the stored vector z. Run in a copy: python3 dump.py FOLDER NAME OUT."""
import sys, pickle, time, json
sys.path.insert(0, sys.argv[1])
import relax, certify, proof
import numpy as np
t = time.time()
name = sys.argv[2]
q, P, z, lam = certify.load(name)
C = proof.Certificate(q, P, z, lam)
out = dict(name=name, q=q, lam=np.array(lam), value=C.value, cost=list(C.cost), blocks=[], rows=np.array(getattr(P, "rows", [])))
for a, b in enumerate(P.blocks):
    d = dict(name=b.name, dag=b.dag, odd=b.odd, one=b.one, ops=b.ops, polys=b.polys, shifts=b.shifts, full=C.full[a], scale=b.scale, middle=b.middle, star0=b.star[0], boxes=b.boxes)
    if b.one:
        d["alpha"], d["beta"] = z[a][b.kept] * b.star[0], z[a][b.kept + 1:]
    out["blocks"].append(d)
    print(f"{b.name}: {b.n} operators, {b.kept} classes, {np.count_nonzero(C.full[a])} entries, largest |Z| {abs(C.full[a]).max():.3f}, cost {C.cost[a]:.2f}", flush=True)
r = P.c - P.moments([b.count * x for b, x in zip(P.blocks, z)]) - P.B.T @ lam
print(f"value {C.value:.9f} r0 {r[0]:.9f} sum|r| {abs(r[1:]).sum():.3e} moments {len(r)} time {time.time()-t:.0f}")
json.dump(dict(U=float(q["U"]), tp=float(q["tp"]), density=q["density"], mu=float(lam[0]), value=float(C.value)), open(sys.argv[3].replace(".pkl", ".head.json"), "w"))
X = []
if "still" in q:                              # the certificates of ../fermions are only used for positivity: their identity has been checked before
    # names of the products X behind the stationarity rows, in the order of the author's list of rows
    names = P.words.names()
    known = P.B.shape[1]
    creators = names[:known, 2:32:4].sum(axis=1)
    which = np.nonzero((creators > 0) & (creators <= q["still"]))[0]
    import scipy.sparse as sp
    parts = [(*P.words.still(which, part), P.couplings[part]) for part in range(3) if P.couplings[part]]
    row, key, val = (np.concatenate(x) for x in zip(*((r_, k, v * f) for r_, k, v, f in parts)))
    keep = ~np.isin(row, np.unique(row[key < 0]))
    M = sp.csr_matrix((val[keep], (row[keep], key[keep])), shape=(len(which), known)); M.eliminate_zeros()
    full = np.nonzero(np.diff(M.indptr) > 0)[0]
    assert P.rows[0] == 0 and (np.diff(P.rows) > 0).all() and P.rows[-1] <= len(full)
    X = which[full[P.rows[1:] - 1]]
    assert abs(M[full[P.rows[1:] - 1]] - P.B[1:]).max() == 0
    out["X"] = names[X]                          # 33 numbers each: 8 sites (dx, dy, creators, annihilators) and the ballot number
out["r"], out["c"], out["Brow0"] = np.asarray(r).ravel(), np.asarray(P.c).ravel(), P.B[0].toarray().ravel()
pickle.dump(out, open(sys.argv[3], "wb"), protocol=4)
print("stationarity operators", len(X), "largest multiplier", abs(lam[1:]).max(), f"time {time.time()-t:.0f}")
