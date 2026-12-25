"""Step 6 on small exact cells (own code).  Patch with open edges, torus of mirrored copies (two in every open direction).
(1) product of the patch ground states in the mirrored tiling: <H_torus> = copies E_open - (J/4) sum over seams n_i n_i, seam hopping and S.S vanish;
(2) E_open >= E0(torus, same density) + (J/8) sum_i m_i n_i^2 with the true densities, and with the least value over all densities.
Everything per patch.  usage: python3 open_test.py"""
import itertools, math, sys, time
import numpy as np, scipy.sparse.linalg as sla
from fractions import Fraction as Fr
import refeval as r, states as s, table as t


class Patch:
    """a x b sites, x periodic if po else open, y open."""
    def __init__(p, a, b, po): p.a, p.b, p.po, p.V = a, b, po, a * b
    def bonds(p):
        o = []
        for x in range(p.a):
            for y in range(p.b):
                if x + 1 < p.a or (p.po and p.a > 2): o.append((x * p.b + y, ((x + 1) % p.a) * p.b + y))
                if y + 1 < p.b: o.append((x * p.b + y, x * p.b + y + 1))
        return o


def lowest(H, k=1):
    if H.shape[0] < 300: w, v = np.linalg.eigh(H.toarray()); return w[0], v[:, 0]
    w, v = sla.eigsh(H, k=k, which="SA", tol=1e-10); i = np.argmin(w); return w[i], v[:, i]


def terms(bonds, kind, U, V): return sum([r.hopping(i, j, 1.) + (r.exchange(i, j, U) if kind == "tj" else []) for i, j in bonds], []) + ([] if kind == "tj" else [(U, r.number(i, 0) + r.number(i, 1)) for i in range(V)])


def case(a, b, po, kind, U, u, d, torus_energy=True):
    t0 = time.time(); B = 3 if kind == "tj" else 4; p = Patch(a, b, po); sp = s.Space(p.V, B, u, d); H = r.matrix(sp, terms(p.bonds(), kind, U, p.V)); e, v = lowest(H)
    dens = (r.UPS[sp.D] + r.DNS[sp.D]).T @ v ** 2; m = np.array([(x in (0, a - 1)) * (not po) + (a == 1 and not po) + (y in (0, b - 1)) + (b == 1) for x in range(a) for y in range(b)])
    cx = 1 if po else 2; ax, by = a * cx, 2 * b; copies = 2 * cx; J = U if kind == "tj" else 0.
    true = J / 8 * (m * dens ** 2).sum(); least = float(t.seam(a, b, "PO" if po else "O", u + d, Fr(str(U)))) * p.V if kind == "tj" and b > 1 else 0.; out = f"{kind} U/J={U} patch {a}x{b} {'PO' if po else 'O'} N={u}+{d}: E_open {e:.8f}"
    if torus_energy:
        cell = s.Cell((ax, 0), (0, by)); best = np.inf; N = copies * (u + d)
        for uu in {N // 2 + N % 2}:                                                              # least |S_z| holds the lowest state of every spin multiplet
            big = s.Space(ax * by, B, uu, N - uu); E, _ = lowest(s.hamiltonian(cell, big, (kind, U, 0.))); best = min(best, E)
        ok = e >= best / copies + least - 1e-9; out += f"  torus {ax}x{by} / copies {best / copies:.8f}  + seams least {least:.6f}, true {true:.6f}: {'ok' if ok else 'VIOLATED'} (margin {e - best / copies - least:.5f}, without the seam term {e - best / copies:.5f})"
    print(out + f"  ({time.time() - t0:.0f} s)", flush=True); return e, v, sp, dens, m, true


def product(a, b, po, J, u, d, kind="tj"):
    """The trial state itself, all signs explicit: creation operators of copy 0, then copy 1, ..; energy with the Hamiltonian of the torus."""
    e, v, sp, dens, m, true = case(a, b, po, kind, J, u, d, False); cx = 1 if po else 2; copies = 2 * cx; ax, by = a * cx, 2 * b; cell = s.Cell((ax, 0), (0, by)); V = a * b; B = sp.b
    place = []                                                                                   # patch copy -> sites of the torus, mirrored
    for X in range(cx):
        for Y in range(2):
            place.append([cell.at[((x if X == 0 else 2 * a - 1 - x), (y if Y == 0 else 2 * b - 1 - y))] for x in range(a) for y in range(b)])
    if copies == 2: combos = [(i, j) for i in range(len(v)) for j in range(len(v)) if abs(v[i] * v[j]) > 1e-14]
    else: combos = [c for c in itertools.product(range(len(v)), repeat=copies) if abs(np.prod(v[list(c)])) > 1e-12]
    c = np.array(combos); D = np.zeros((len(c), ax * by), np.int8); amp = np.prod(v[c], 1)
    for k in range(copies): D[:, place[k]] = sp.D[c[:, k]]
    order = [x for k in range(copies) for x in place[k]]; amp = amp * r.order_sign(D, order)     # C_order[0] C_order[1] .. = sign C_0 C_1 ..
    big = s.Space(ax * by, B, copies * u, copies * d); H = s.hamiltonian(cell, big, (kind, J, 0.)); psi = np.zeros(len(big.D)); psi[big.find(D)] = amp; E = psi @ (H @ psi)
    print(f"   product of {copies} mirrored patches {a}x{b} N={u}+{d}: norm {psi @ psi:.10f}  <H_torus> {E:.10f}  copies (E_open - seam term) {copies * (e - (true if kind == 'tj' else 0.)):.10f}   difference {E - copies * (e - (true if kind == 'tj' else 0.)):+.1e}"
          + ("" if u == d else "   (S_z S_z of polarised patches is not averaged here)"), flush=True)


if __name__ == "__main__":
    product(3, 2, True, .4, 1, 1); product(3, 2, True, .4, 2, 2); product(2, 2, False, .4, 1, 1); product(3, 2, True, 8., 2, 2, "hubbard")
    for J in (.4, 2.):
        for u, d in ((1, 0), (1, 1), (2, 1), (2, 2), (3, 2), (3, 3)): case(3, 2, True, "tj", J, u, d)
    for J in (.4, 2.):
        for u, d in ((1, 0), (1, 1)): case(2, 2, False, "tj", J, u, d)
    for u, d in ((1, 1), (2, 1), (2, 2)): case(3, 2, True, "hubbard", 8., u, d)
