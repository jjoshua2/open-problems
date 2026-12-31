"""Takes the certificate data out of a scratch copy of the author's folder (nothing is evaluated here).

    python3 -I is not possible (needs the author's modules): python3 extract.py COPY 3 OUT.npz

Stored: strings of the four operator blocks (hi, lo masks), kinds, scales, the matrices z in the author's basis, the basis matrices W of every
sector, the momentum k of every sector and its weight, multipliers lam with the strings A_j of <[H, A_j]> = 0 they belong to; and, only for
comparison at the end, the author's own coefficients r and sizes `most` with their canonical strings."""
import sys, os
copy, h, out = sys.argv[1:4]
sys.path.insert(0, copy)
os.chdir(copy)
import relax, certify, solve
import numpy as np

caught = {}
real = relax.equalities
def spy(lat, sets, rest):
    caught["rest"] = real(lat, sets, rest)
    return caught["rest"]
relax.equalities = spy
P, Z, lam = certify.unpack("8x8pp", h, whole=True)
lat = P.lat
d = dict(h=float(h), points=np.array(lat.points), lam=lam, rest=np.array([caught["rest"][i] for i in P.rest], dtype=np.uint64),
         all_rest=len(caught["rest"]), cells=np.array(lat.cells))
for b, (B, Zb) in enumerate(zip(P.blocks, Z)):
    d[f"ops{b}"] = np.array(B.ops, dtype=np.uint64)
    d[f"kind{b}"], d[f"scale{b}"] = B.kind, B.scale
    d[f"weight{b}"], d[f"sector_k{b}"] = P.weights[b], np.array([B.k[c] for c in B.column])
    d[f"phase{b}"] = B.phase[:, B.column]
    for s, (W, z) in enumerate(zip(B.real, Zb)):
        d[f"W{b}_{s}"], d[f"z{b}_{s}"] = W.toarray(), z
Zl = certify.lifted(Z)
r = solve.floor(P, Zl, lam)[1]
d["author_r"], d["author_most"], d["author_masks"] = r, P.most, P.source.masks()
np.savez(out, **d)
print("stored", out, [len(B.ops) for B in P.blocks], "rows", len(lam), "of", len(caught["rest"]))
