"""Turns a stored certificate of square-range into plain numbers X_ij(r), d_i, x0_j, lam_e for my own programs.

    python3 export1.py <copy of square-range> <certificate name> <L or 'every'> <output stem>

Only data is taken from the author's code: the operator list, the map (class of entries -> i, j, r, sign), the list of
three- and five-spin operators, and the lifts d. Whatever this map is, my programs test positivity and the identity of the same numbers."""
import struct
import sys
sys.dont_write_bytecode = True
import numpy as np
folder, name, cell, out = sys.argv[1:5]
sys.path.insert(0, folder)
import proof, relax, replay
from certify import load, room, tables
T = tables()
x, lam, J2, _ = load(f"{folder}/certificates/{name}.npz")
P = relax.Relaxation(T, (1, J2))
kept = {}
original = proof.exact_floor
def keep(P, x, lam, d):
    kept["d"] = d
    return original(P, x, lam, d)
if cell == "every":
    proof.exact_floor = keep
    low = proof.everywhere(P, x, lam, replay.GRID_POINTS)
    d = kept["d"]
else:
    d = proof.lifts(P, x, room(P, proof.least(P, x, int(cell))))
    low = original(P, x, lam, d) if proof.positive(P, x, d, int(cell)) else None
print(name, cell, "author's floor %.17g" % float(low), "exact", low, flush=True)
save = dict(unit=P.unit, author=float(low), J=np.array(P.integer), blocks=len(P.blocks))
f = open(out + ".bin", "wb")
I = lambda *v: f.write(struct.pack("<%di" % len(v), *map(int, v)))
def sites(t, s):
    I(t, len(s), *[c for p in s for c in p])
I(1, *P.integer); f.write(struct.pack("<d", 2.0**42)); I(len(P.blocks))
entry = np.dtype([("i", "<i4"), ("j", "<i4"), ("x", "<i4"), ("y", "<i4"), ("w", "<i8")])
constant = 0
for b, B in enumerate(P.blocks):
    s, nr = P.start[b], len(B.r)
    full = np.zeros(len(B.i) * nr, dtype=np.int64)
    full[B.at] = x[s:s + B.count][B.member] * np.sign(B.sign).astype(np.int64)
    full = full.reshape(-1, nr)
    origin = np.nonzero((B.r == 0).all(1))[0][0]
    I(B.kind, B.n)
    for t, q in B.ops:
        sites(t, q)
    if B.identity:
        s += B.count
        lone = x[s:s + len(B.lone)][B.lone_member] * B.lone_sign.astype(np.int64)
        x00 = int(x[s + len(B.lone)]); constant += x00
        I(1); f.write(lone.astype("<i8").tobytes())
        save[f"lone{b}"], save[f"x00{b}"] = lone, x00
    else:
        I(0)
    lifted = full.copy()
    lifted[B.i == B.j, origin] += d[b]
    a, r = np.nonzero(lifted)
    e = np.zeros(len(a), dtype=entry)
    e["i"], e["j"], e["x"], e["y"] = B.i[a], B.j[a], B.r[r, 0], B.r[r, 1]
    e["w"] = lifted[a, r] * np.where(B.i[a] == B.j[a], 1, 2)
    f.write(struct.pack("<q", len(e))); f.write(e.tobytes())
    save.update({f"X{b}": full, f"d{b}": d[b], f"i{b}": B.i, f"j{b}": B.j, f"r{b}": B.r, f"factor{b}": B.factor, f"kind{b}": B.kind,
                 f"centre{b}": B.centre, f"to{b}": B.to, f"flip{b}": B.flip})
    print("block", b, "operators", B.n, "entries", len(e), "largest d (scaled)", (d[b] / B.factor**2).max() / P.unit * 2.0**-44, flush=True)
f.write(struct.pack("<q", constant))
eq = [T.equalities[i] for i in P.eq_ids]
I(len(eq))
for (t, q), l in zip(eq, lam):
    sites(t, q); f.write(struct.pack("<q", int(l)))
f.close()
np.savez(out + ".npz", **save)
