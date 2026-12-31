"""Both sides of the certificates' identity in Slater determinants on REAL cells (Wick's theorem, products not normal ordered, no tables).

    python3 slater.py WORKDIR CASE NAME ...          needs WORKDIR/wick (../../fermions/breaker/wick.cpp, read and compiled again)

  <H>/V  =?  constant + mu (n - n0) + sum Z_ij(r) <(O_i - m_i)' T_r (O_j - m_j)> + alpha + 2 beta.<O - m> + sum_X lam_X <[H, X]>
beta and X are averaged over the eight point operations (these states have none). Polarised determinants are averaged over spin rotations with 5 Gauss-Legendre
nodes in cos(angle): exact up to total spin 9, ten operators reach 5. Random orbitals are averaged over all translations of the cell. The last line of every
case repeats the first certificate with the same entry of Z changed by a factor 1 + 1e-6 as in identity.py: the difference must appear."""
import sys, pickle, json, time, struct, subprocess, os
import numpy as np
from common import *
W, case, names = sys.argv[1], sys.argv[2], sys.argv[3:]
rng = np.random.default_rng(20261225)

def waves(Lx, Ly, anti, n):
    """n real plane-wave orbitals in complete pairs +k, -k, chosen at random."""
    x, y = (a.ravel() for a in np.meshgrid(np.arange(Lx), np.arange(Ly), indexing="ij"))
    ks = [(2 * np.pi * a / Lx, 2 * np.pi * (b + (0.5 if anti else 0)) / Ly) for a in range(Lx) for b in range(Ly)]
    used, cols = [], []
    for i in rng.permutation(len(ks)):
        k = np.array(ks[i])
        if any(min(abs(np.exp(1j * (k - s * q)) - 1).max() for s in (1, -1)) < 1e-9 for q in used): continue
        new = [v / np.linalg.norm(v) for v in (np.cos(k[0] * x + k[1] * y), np.sin(k[0] * x + k[1] * y)) if np.linalg.norm(v) > 1e-6]
        if len(cols) + len(new) <= n: cols += new; used.append(k)
        if len(cols) == n: break
    return np.array(cols).T
def orbitals(V, n): return np.linalg.qr(rng.normal(size=(V, n)))[0]
def states(up, dn):
    V = up.shape[0]
    if up is dn: P = up @ up.T; return [(1.0, np.block([[P, 0 * P], [0 * P, P]]))]
    x, w = np.polynomial.legendre.leggauss(5); out = []
    for c, ww in zip(x, w):
        t = np.arccos(c) / 2; R = np.kron(np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]), np.eye(V))
        A = np.zeros((2 * V, 2 * V)); A[:V, :V] = up @ up.T; A[V:, V:] = dn @ dn.T
        out.append((ww / 2, R @ A @ R.T))
    return out
CASES = {
    "a": lambda: ("plane waves 14+14", 6, 6, False, *(lambda p: (states(p, p), False))(waves(6, 6, False, 14))),
    "b": lambda: ("plane waves 29+29", 8, 8, True, *(lambda p: (states(p, p), False))(waves(8, 8, True, 29))),
    "c": lambda: ("polarised plane waves 15+8, averaged over spin rotations", 5, 7, True, states(waves(5, 7, True, 15), waves(5, 7, True, 8)), False),
    "d": lambda: ("random orbitals 11+11, averaged over 25 translations", 5, 5, True, *(lambda p: (states(p, p), True))(orbitals(25, 11))),
    "e": lambda: ("random orbitals 10+10, averaged over 25 translations", 5, 5, False, *(lambda p: (states(p, p), True))(orbitals(25, 10))),
    "f": lambda: ("polarised plane waves 25+11, averaged over spin rotations", 6, 6, False, states(waves(6, 6, False, 25), waves(6, 6, False, 11)), False),
    "g": lambda: ("polarised random orbitals 4+2, averaged over spin rotations and 25 translations", 5, 5, True, states(orbitals(25, 4), orbitals(25, 2)), True),
}
if __name__ == "__main__":
    t0 = time.time()
    label, Lx, Ly, anti, st, trans = CASES[case]()
    D = [pickle.load(open(f"{W}/{n}.pkl", "rb")) for n in names]; const = json.load(open(f"{W}/identity.json")); ref = D[0]["blocks"]
    polys, base, entries, slots, at = [], [], [], [], 0
    for ib, b in enumerate(ref):
        for d in D: assert d["blocks"][ib]["polys"] == b["polys"] and (d["blocks"][ib]["scale"] == 1).all()
        base.append(len(polys)); polys += b["polys"]
        i, j, k = np.nonzero(np.any([d["blocks"][ib]["full"] != 0 for d in D], axis=0))
        slots.append((at, i, j, k)); at += len(i)
        entries.append(np.stack([base[-1] + i, base[-1] + j, b["shifts"][k, 0], b["shifts"][k, 1]], axis=1))
    lin = []
    def L(p): polys.append(p); lin.append([-1, len(polys) - 1, 0, 0]); return len(lin) - 1
    o = (0, 0); nb = [i for i, b in enumerate(ref) if b["one"]][0]
    one = [L(p) for p in ref[nb]["polys"]]; turned = [L([(a / 8, u) for g in POINT for a, u in image(p, g)]) for p in ref[nb]["polys"]]
    dens = L([(1, [cr(o, s), an(o, s)]) for s in (UP, DN)])
    E = [L(bond(o, (1, 0)) + bond(o, (0, 1))), L(bond(o, (1, 1)) + bond(o, (1, -1))), L(dbl(o))]
    table = {}
    for d in D:
        for x in d["X"]: table.setdefault(tuple(int(v) for v in x), None)
    need_tp = any(d["q"]["tp"] for d in D)
    for x in table:
        three = [[], [], []]
        for g in POINT:
            q = parts(image(product(x), g))
            for a in range(3):
                if a != 1 or need_tp: three[a] += [(c / 8, u) for c, u in q[a]]
        table[x] = [L(p) for p in three]
    fn = f"{W}/slater_{case}.bin"
    with open(fn, "wb") as f:
        f.write(struct.pack("<7i", Lx, Ly, int(anti), len(st), int(trans), len(polys), 0)[:24])
        for p in polys:
            f.write(struct.pack("<i", len(p)))
            for a, u in p: f.write(struct.pack(f"<di{4 * len(u)}i", a, len(u), *[int(v) for q in u for v in q]))
        f.write(struct.pack("<i", at + len(lin))); f.write(np.concatenate(entries + [np.array(lin)]).astype(np.int32).tobytes())
        for w, g in st: f.write(struct.pack("<d", w)); f.write(np.ascontiguousarray(g, float).tobytes())
    subprocess.run([f"{W}/wick", fn, fn + ".out"], check=True)
    r = np.fromfile(fn + ".out"); os.remove(fn); os.remove(fn + ".out"); lv = r[at:]; n = lv[dens]
    print(f"{label}: cell {Lx} x {Ly} {'PA' if anti else 'P'}, density {n:.6f}, {at} Gram numbers, {len(table)} products X, {time.time()-t0:.0f} s", flush=True)
    w = np.array([kind == "w" for kind, _ in ref[0]["ops"]])
    for name, d in list(zip(names, D)) + [("changed", D[0])]:
        q, lam = d["q"], d["lam"]; tot, low = 0.0, {}
        for ib, b in enumerate(d["blocks"]):
            s0, i, j, k = slots[ib]; g = r[s0:s0 + len(i)].copy(); z = b["full"][i, j, k].copy()
            if name == "changed" and ib == 0: e = np.nonzero((abs(z) > 1e-3) & w[i] & w[j] & (i != j) & (abs(b["shifts"][k]).sum(axis=1) > 0))[0][100]; z[e] *= 1 + 1e-6
            if b["one"]:
                m, M = b["middle"], lv[one]; g += -m[i] * M[j] - m[j] * M[i] + m[i] * m[j]
                x = z @ g + b["alpha"] + 2 * b["beta"] @ (lv[turned] - m); y = x + 2 * b["beta"] @ (M - lv[turned])
            else: x = y = z @ g
            tot += x; low[b["name"]] = y
        sta = sum(l * (lv[table[tuple(int(v) for v in x)][0]] + (q["tp"] * lv[table[tuple(int(v) for v in x)][1]] if q["tp"] else 0) + q["U"] * lv[table[tuple(int(v) for v in x)][2]]) for l, x in zip(lam[1:], d["X"]))
        en = lv[E[0]] + q["tp"] * lv[E[1]] + q["U"] * lv[E[2]]; c = const[name if name != "changed" else names[0]]["constant"]
        fl = c + lam[0] * (n - q["density"])
        print(f"   {name:20s} energy {en:+.12f} certificate {fl + tot + sta:+.12f} difference {en - fl - tot - sta:+.1e}   (floor {fl:.6f}, sum of blocks {tot:.6f}, least block {min(low.values()):+.1e}, stationarity {sta:+.1e})", flush=True)
    print(f"   time {time.time()-t0:.0f} s", flush=True)
