"""Referee's test of the certificate identity on Slater determinants at real cell sizes (Wick's theorem, wick.cpp).

For every stored entry Z_ij(r) the Gram number <O_i' T_r O_j> is computed on the cell itself, averaged over all translations when the determinant has no
translation symmetry. Then, for each certificate,
   <H>/V  =?  const + lam0 (n - n0) + sum Z_ij(r) <(O_i-m_i)' T_r (O_j-m_j)> + alpha + 2 beta.<O-m> + sum_X lam_X <[H, mean of the images of X]>.
Spin-polarised determinants are averaged over rotations with 5 Gauss-Legendre nodes in cos(beta) (exact up to rank 9; products have rank 8 at most)."""
import sys, pickle, subprocess, time, itertools, os
import numpy as np
from ed_test import load, PT, image
UP, DN = 0, 1

def H_terms(sites, tp, U):
    bonds, out = set(), []
    for (x, y) in sites:
        for dx, dy, t in ((1,0,1.0),(-1,0,1.0),(0,1,1.0),(0,-1,1.0),(1,1,tp),(1,-1,tp),(-1,1,tp),(-1,-1,tp)):
            if t: bonds.add((tuple(sorted([(x, y), (x+dx, y+dy)])), t))
        out.append((U, [(x,y,UP,1), (x,y,UP,0), (x,y,DN,1), (x,y,DN,0)]))
    for ((a, b), t) in bonds:
        for s in (UP, DN): out += [(-t, [(*a,s,1), (*b,s,0)]), (-t, [(*b,s,1), (*a,s,0)])]
    return out
def commutator(X, tp, U):
    out = []
    for c, w in X:
        for h, v in H_terms({(x, y) for x, y, _, _ in w}, tp, U): out += [(h*c, v + w), (-h*c, w + v)]
    return out
def energy_terms(tp, U):
    E = []
    for dx, dy, t in ((1,0,1.0),(0,1,1.0),(1,1,tp),(1,-1,tp)):
        if t:
            for s in (UP, DN): E += [(-t, [(0,0,s,1), (dx,dy,s,0)]), (-t, [(dx,dy,s,1), (0,0,s,0)])]
    return E + [(U, [(0,0,UP,1), (0,0,UP,0), (0,0,DN,1), (0,0,DN,0)])]

def means(Lx, Ly, anti, states, trans, polys, entries, tag):
    fn = f"/tmp/brk_c/{tag}.bin"
    with open(fn, "wb") as f:
        I = lambda *v: f.write(np.array(v, np.int32).tobytes()); F = lambda v: f.write(np.array([v], float).tobytes())
        I(Lx, Ly, int(anti), len(states), int(trans), len(polys))
        for p in polys:
            I(len(p))
            for a, u in p:
                F(a); I(len(u))
                for o in u: I(*[int(v) for v in o])
        I(len(entries)); f.write(np.array(entries, np.int32).tobytes())
        for w, g in states: F(w); f.write(np.ascontiguousarray(g, float).tobytes())
    subprocess.run(["nice", "-n", "5", "/tmp/brk_c/wick", fn, fn + ".out"], check=True)
    r = np.fromfile(fn + ".out"); os.remove(fn); os.remove(fn + ".out")
    return r

def spin_states(phi_up, phi_dn):
    """Determinant with real orbitals (columns) for up and down, averaged over spin rotations: list of (weight, g on site + V * spin)."""
    V = phi_up.shape[0]
    if phi_up.shape == phi_dn.shape and np.allclose(phi_up @ phi_up.T, phi_dn @ phi_dn.T):
        P = phi_up @ phi_up.T
        return [(1.0, np.block([[P, 0*P], [0*P, P]]))]
    x, w = np.polynomial.legendre.leggauss(5)
    out = []
    for c, ww in zip(x, w):
        b = np.arccos(c) / 2
        R = np.array([[np.cos(b), -np.sin(b)], [np.sin(b), np.cos(b)]])
        A = np.zeros((2*V, 2*V)); A[:V, :V] = phi_up @ phi_up.T; A[V:, V:] = phi_dn @ phi_dn.T
        K = np.kron(R, np.eye(V))
        out.append((ww / 2, K @ A @ K.T))
    return out

def test(label, Lx, Ly, anti, states, trans, certs, tag="wick"):
    t0 = time.time()
    certs = [c for c in certs if min(Lx, Ly) >= c["q"]["odd"][0]]
    base, polys, entries, slots = [], [], [], []
    ref = certs[0]["blocks"]
    for ib, b in enumerate(ref):
        base.append(len(polys))
        for c in certs: assert c["blocks"][ib]["polys"] == b["polys"] and (c["blocks"][ib]["scale"] == 1).all() and (c["blocks"][ib]["shifts"] == b["shifts"]).all()
        polys += [[(float(a), u) for a, u in p] for p in b["polys"]]
        mask = np.any([c["blocks"][ib]["full"] != 0 for c in certs], axis=0)
        I, J, K = np.nonzero(mask)
        slots.append((len(entries) and sum(len(e) for e in entries), I, J, K))
        entries.append(np.stack([base[-1] + I, base[-1] + J, b["shifts"][K][:, 0], b["shifts"][K][:, 1]], axis=1))
    lin = []
    def L(p): polys.append(p); lin.append([-1, len(polys) - 1, 0, 0]); return len(lin) - 1
    nb = [i for i, b in enumerate(ref) if b["one"]][0]
    lo = [L([(float(a), u) for a, u in p]) for p in ref[nb]["polys"]]
    dens = L([(1.0, [(0,0,s,1), (0,0,s,0)]) for s in (UP, DN)])
    en, st = {}, {}
    for c in certs:
        q = c["q"]
        en[c["name"]] = L(energy_terms(q["tp"], float(q["U"])))
        st[c["name"]] = [L([(a / 8, u) for g in PT for a, u in commutator(image(X, g), q["tp"], float(q["U"]))]) for X in c["X"]]
    nE = sum(len(e) for e in entries)
    r = means(Lx, Ly, anti, states, trans, polys, np.concatenate(entries + [np.array(lin)]), tag)
    lv = r[nE:]
    n = lv[dens]
    print(f"{label}: cell {Lx}x{Ly} {'PA' if anti else 'P'}, density {n:.6f}, {nE} Gram numbers, {time.time()-t0:.0f}s", flush=True)
    for c in certs:
        q, lam = c["q"], c["lam"]
        rhs = c["const"] + lam[0] * (n - q["density"]); tot = 0.0; low = 1e9
        corr = 0.0
        for ib, b in enumerate(c["blocks"]):
            s0, I, J, K = slots[ib]
            g = r[s0: s0 + len(I)].copy(); z = b["full"][I, J, K]
            if b["one"]:
                m = b["middle"]; M = lv[lo]
                g += -m[I] * M[J] - m[J] * M[I] + m[I] * m[J]
                x = z @ g + b["alpha"] + 2 * b["beta"] @ (M - m)
                corr = 2 * (b["beta_sym"] - b["beta"]) @ (M - m)
            else: x = z @ g
            tot += x; low = min(low, x)
        sta = lam[1:] @ lv[st[c["name"]]]
        e = lv[en[c["name"]]]
        print(f"   {c['name']:16s} energy {e:+.10f}  certificate side {rhs + tot + sta:+.10f}  difference {e - rhs - tot - sta:+.2e}, with beta averaged over the point operations {e - rhs - tot - sta - corr:+.2e}   (blocks {tot:.4f}, smallest block {low:+.1e}, stationarity {sta:+.2e}, floor {rhs:.4f})", flush=True)

def symmetrise_beta(c):
    """Mean of beta over the eight images of each operator (own matching of images, up to translation and sign)."""
    for b in c["blocks"]:
        if not b["one"]: continue
        def canon(p):
            mx = min(o[0] for _, u in p for o in u); my = min(o[1] for _, u in p for o in u)
            d = {}
            for a, u in p:
                v = [(x - mx, y - my, s, k) for x, y, s, k in u]
                # sort creation and annihilation operators separately after normal ordering is not needed: the lists of the author keep c' left of c for E, PP, TT
                k = [0 if o[3] else 1 for o in v]
                assert k == sorted(k), "not normal ordered"
                sg = 1
                key = [(0 if o[3] else 1, o[0], o[1], o[2]) for o in v]
                for i in range(len(key)):
                    for j in range(i + 1, len(key)):
                        if key[i] > key[j]: sg = -sg
                d[tuple(sorted(key))] = d.get(tuple(sorted(key)), 0) + a * sg
            return frozenset((k, v) for k, v in d.items() if v)
        table = {}
        for i, p in enumerate(b["polys"]): table[canon(p)] = (i, 1)
        for i, p in enumerate(b["polys"]):
            neg = frozenset((k, -v) for k, v in canon(p))
            table.setdefault(neg, (i, -1))
        out = np.zeros(len(b["polys"])); worst = 0
        dag = lambda p: [(a, [(x, y, s, 1 - d) for x, y, s, d in reversed(u)]) for a, u in p]
        for i, p in enumerate(b["polys"]):
            for g in PT:
                im = image(p, g)
                k = canon(im)
                if k not in table: k = canon(dag(im))
                j, sg = table[k]
                out[i] += sg * b["beta"][j] / 8
        b["beta_sym"] = out
        c["beta_asym"] = abs(out - b["beta"]).max()
    return c
