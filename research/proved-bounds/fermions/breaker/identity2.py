"""Referee's check of the operator identity behind one certificate, on the infinite lattice (own normal ordering, own reduction).

Takes from the author only: operator word lists, Z_ij(r), means m, alpha, beta, multipliers lam and which X belongs to which multiplier.
The state is only assumed to be translation invariant, real, SU(2) invariant and to conserve the particle number: the eight point
operations are NOT used (rectangles, antiperiodic cells), and each X is replaced by the mean over its eight images.
Steps: (1) expand.cpp writes W = E_site - (certificate) as normal-ordered words modulo translation;
(2) here W is averaged over hermitian conjugation and over SU(2) (projector on invariants of the
total spin, built from the commutators of S with c' and c); (3) what is left besides the constant is summed up.
"""
import sys, pickle, subprocess, itertools, collections, time
import numpy as np

UP, DN = 0, 1
name = sys.argv[1]
only = sys.argv[2] if len(sys.argv) > 2 else ""
D = pickle.load(open(f"/tmp/brk_c/{name}.pkl", "rb"))
q, lam = D["q"], D["lam"]
t0 = time.time()

def cr(a, s): return (a[0], a[1], s, 1)
def an(a, s): return (a[0], a[1], s, 0)

polys, lines = [], []
def poly(p):
    polys.append(p)
    return len(polys) - 1

# my own Hamiltonian: every bond that touches the sites of X, once
def H_terms(sites, tp, U):
    bonds, out = set(), []
    for (x, y) in sites:
        for dx, dy, t in ((1,0,1.0),(-1,0,1.0),(0,1,1.0),(0,-1,1.0),(1,1,tp),(1,-1,tp),(-1,1,tp),(-1,-1,tp)):
            if t:
                bonds.add((tuple(sorted([(x, y), (x+dx, y+dy)])), t))
        out.append((U, [cr((x,y),UP), an((x,y),UP), cr((x,y),DN), an((x,y),DN)]))
    for ((a, b), t) in bonds:
        for s in (UP, DN):
            out += [(-t, [cr(a,s), an(b,s)]), (-t, [cr(b,s), an(a,s)])]
    return out

def commutator(X, tp, U):
    out = []
    for c, w in X:
        sites = {(x, y) for x, y, _, _ in w}
        for h, v in H_terms(sites, tp, U):
            out += [(h*c, v + w), (-h*c, w + v)]
    return out

jobs = []
WIDE = {}
o = (0, 0)
E = [(-1.0, [cr(o,s), an(e,s)]) for e in ((1,0),(0,1)) for s in (UP,DN)] + [(-1.0, [cr(e,s), an(o,s)]) for e in ((1,0),(0,1)) for s in (UP,DN)]
E += [(-q["tp"], w) for e in ((1,1),(1,-1)) for s in (UP,DN) for w in ([cr(o,s), an(e,s)], [cr(e,s), an(o,s)])] if q["tp"] else []
E += [(float(q["U"]), [cr(o,UP), an(o,UP), cr(o,DN), an(o,DN)])]
jobs.append(("L", 1.0, poly(E)))
jobs.append(("L", -lam[0], poly([(1.0, [cr(o,UP), an(o,UP)]), (1.0, [cr(o,DN), an(o,DN)]), (-q["density"], [])])))
for l, X in zip(lam[1:], D["X"]):          # X is replaced by the mean over its eight images, the Hamiltonian stays the same
    for g in ((1,0,0,1),(-1,0,0,1),(1,0,0,-1),(-1,0,0,-1),(0,1,1,0),(0,-1,1,0),(0,1,-1,0),(0,-1,-1,0)):
        gX = [(c, [(g[0]*x + g[1]*y, g[2]*x + g[3]*y, s, d) for x, y, s, d in w]) for c, w in X]
        jobs.append(("L", -l / 8, poly(commutator(gX, q["tp"], q["U"]))))
nent = 0
for b in D["blocks"]:
    base = len(polys)
    for p, s, m in zip(b["polys"], b["scale"], b["middle"]):
        assert b["one"] or m == 0
        poly([(float(a) * s, [tuple(int(v) for v in x) for x in u]) for a, u in p] + ([(-float(m), [])] if m else []))
    I, J, K = np.nonzero(b["full"])
    for i, j, k in zip(I, J, K):
        jobs.append(("G", -b["full"][i, j, k], base + i, base + j, int(b["shifts"][k][0]), int(b["shifts"][k][1])))
    nent += len(I)
    pts = np.array([[(x, y) for x, y in list({(v[0], v[1]) for _, u in p for v in u})] + [(None, None)] * 0 for p in b["polys"]], dtype=object)
    for k in range(len(b["shifts"])):
        ii, jj = np.nonzero(b["full"][:, :, k])
        if len(ii):
            lo = np.array([[min(a[0] for a in p), min(a[1] for a in p)] for p in pts]); hi = np.array([[max(a[0] for a in p), max(a[1] for a in p)] for p in pts])
            r = b["shifts"][k]
            w = np.maximum(hi[ii], hi[jj] + r) - np.minimum(lo[ii], lo[jj] + r) + 1
            WIDE[b["name"]] = max(WIDE.get(b["name"], 0), int(w.max()))
    if b["one"]:
        jobs.append(("L", -float(b["alpha"]), poly([(1.0, [])])))
        for j in range(len(b["ops"])):
            jobs.append(("L", -2 * float(b["beta"][j]), base + j))
if only == "break":                      # sensitivity: change one entry
    k = next(k for k, j in enumerate(jobs) if j[0] == "G" and abs(j[1]) > 0.01)
    jobs[k] = (jobs[k][0], jobs[k][1] * (1 + 1e-6)) + jobs[k][2:]
tag = f"/tmp/brk_c/{name}"
with open(tag + ".job", "w") as f:
    for p in polys:
        f.write(f"P {len(p)}\n")
        for a, u in p:
            f.write(f"{float(a)!r} {len(u)} " + " ".join(f"{x} {y} {s} {d}" for x, y, s, d in u) + "\n")
    for j in jobs:
        f.write(" ".join([j[0], repr(float(j[1]))] + [str(int(v)) for v in j[2:]]) + "\n")
print(name, "polynomials", len(polys), "entries of Z", nent, "written", round(time.time() - t0, 1), "s", flush=True)
subprocess.run(["nice", "-n", "5", "/tmp/brk_c/expand2", tag + ".job", tag + ".out"], check=True)
print("largest side of the box of the sites of an entry, by block:", WIDE)
print("expanded", round(time.time() - t0, 1), "s", flush=True)


# --- reduction by the spin rotations; conjugation (and the point operations, mode 1) are done by expand2.cpp ---
sx = np.array([[0, 1], [1, 0]]) / 2; sy = np.array([[0, -1j], [1j, 0]]) / 2; sz = np.diag([0.5, -0.5])
PROJ = {}
def projector(kinds):
    """Projector on the spin invariants of a product of operators, kinds: 1 creation, 0 annihilation; index: spins, first operator = highest bit.
    [S, c'_s] = sum_u c'_u sigma_us, [S, c_s] = - sum_u sigma_su c_u."""
    if kinds not in PROJ:
        n = len(kinds)
        C = np.zeros((2**n, 2**n), complex)
        for sig in (sx, sy, sz):
            J = np.zeros((2**n, 2**n), complex)
            for a, d in enumerate(kinds):
                m = sig if d == "1" else -sig.T                       # new operators (rows) from old (columns)
                J += np.kron(np.kron(np.eye(2**a), m), np.eye(2**(n - 1 - a)))
            C += J @ J
        w, v = np.linalg.eigh(C)
        z = v[:, w < 1e-9]
        P = z @ z.conj().T
        assert abs(P.imag).max() < 1e-12
        PROJ[kinds] = P.real
    return PROJ[kinds]

res = {}
for line in open(tag + ".out"):
    f = line.split()
    if f[0] == "M":
        mode = int(f[1]); res[mode] = dict(span=int(f[2]), classes=int(f[3]), const=float(f[4]), left=0.0, worst=[])
        continue
    kinds = "" if f[1] == "-" else f[1]
    n = int(f[2]); sk = f[3: 3 + 3*n]; nz = int(f[3 + 3*n]); rest = f[4 + 3*n:]
    v = np.zeros(2**len(kinds))
    for a in range(nz): v[int(rest[2*a])] = float(rest[2*a + 1])
    u = projector(kinds) @ v if kinds else v
    res[mode]["left"] += abs(u).sum()
    if abs(u).max() > 1e-11: res[mode]["worst"].append((float(abs(u).max()), kinds, " ".join(sk)))
for mode, r in res.items():
    r["worst"].sort(reverse=True)
    print(f"{name} {'averaged over the eight point operations' if mode else 'no lattice symmetry of the state used    '}: word box {r['span']}, classes {r['classes']}, constant {r['const']:.12f}, "
          f"author's value {D['value']:.12f}, left after reduction {r['left']:.3e}, constant - left - author's value = {r['const'] - r['left'] - D['value']:+.2e}", flush=True)
pickle.dump(res, open(tag + ".res", "wb"))
print("time", round(time.time() - t0, 1), "s", flush=True)
