"""Independent test of a sums-of-squares certificate on explicit states of the real cell, and an own floor from it.

    python3 verify.py /tmp/brk_b/strip4x8_1-2.pkl [number of states] [seed] [z | j2 | lam]

The last word breaks one number on purpose (one entry of Z by 1%, J2 by 0.001, one multiplier by 1%): the identity must then fail.

The certificate claims, for every state y with the symmetries of the cell:
    E(y)/N = r0 + sum_parts (star/nc) tr(Z G(y)) + sum_e lam_e <[H, A_e]>_y                  (matched matrices Zm)
I take from the author only Z, W, the phases, scales, operator lists and lam. Lattice, Hamiltonian, symmetry group, operators
and all means are my own (states.cpp). States: products of random real singlets on clusters of 2, 4, 6 or 8 sites; the clusters
are compact or scattered over the whole cell. A singlet product need not be an eigenstate: then the stationarity terms count.
The mean over the lattice symmetries is taken explicitly.
Then: Zm + d >= 0 with d from the least eigenvalue, and own floor = r0 - (largest value of sum d tr G), where sum d tr G is expanded
in Pauli words by my own code and each word counts 1.
"""
import ctypes, itertools, os, pickle, sys, time
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
C = None                                    # states.cpp, built for up to 128 or 192 sites


def load(n):
    """g++ -O3 -march=native -shared -fPIC -DNW=2 -o build/states2.so states.cpp (NW=3 for more than 128 sites)"""
    global C
    C = ctypes.CDLL(os.path.join(HERE, "build", f"states{2 if n <= 128 else 3}.so"))
    C.gram.restype = C.bond.restype = C.words_bound.restype = ctypes.c_double


ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)


def lattice(kind, size, points, J2):
    """Bonds and all symmetries of the cell from coordinates alone."""
    W, P = map(int, size.split("x"))
    ring, ring_x = P if kind != "square" else 0, W if kind == "torus" else 0
    assert sorted(points) == [(x, y) for x in range(W) for y in range(P)]
    at = {p: i for i, p in enumerate(points)}
    fold = lambda x, y: (x % ring_x if ring_x else x, y % ring if ring else y)
    pairs = {}
    for (x, y), i in at.items():
        for dx, dy, J in ((1, 0, 1), (0, 1, 1), (1, 1, J2), (1, -1, J2)):
            k = at.get(fold(x + dx, y + dy))
            if k is not None:
                assert (min(i, k), max(i, k)) not in pairs
                pairs[min(i, k), max(i, k)] = J
    if kind == "torus":
        maps = [lambda x, y, a=a, b=b, c=c, u=u, v=v: ((lambda p, q: (q, p) if c else (p, q))((a * x + u) % P, (b * y + v) % P))
                for u in range(P) for v in range(P) for a in (1, -1) for b in (1, -1) for c in (0, 1)]
    elif ring:
        maps = [lambda x, y, a=a, b=b, s=s: (W - 1 - x if a else x, (b * y + s) % ring) for a in (0, 1) for b in (1, -1) for s in range(ring)]
    else:
        maps = [lambda x, y, a=a, b=b, c=c: ((lambda u, v: (v, u) if c else (u, v))(W - 1 - x if a else x, P - 1 - y if b else y))
                for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    group = np.array([[at[m(*p)] for p in points] for m in maps], dtype=np.int32)
    assert len({tuple(g) for g in group}) == len(group)
    for g in group:
        assert all(pairs[min(g[a], g[b]), max(g[a], g[b])] == J for (a, b), J in pairs.items())
    n_edge = {1: sum(J == 1 for J in pairs.values()), 2: sum(J != 1 for J in pairs.values())}
    want = {1: 2 * W * P - (0 if ring_x else P) - (0 if ring else W), 2: 2 * (W if ring_x else W - 1) * (P if ring else P - 1)}
    assert n_edge == want or J2 == 0 or J2 == 1, (n_edge, want)
    return pairs, group


def singlet(k, rng):
    """Random real state of total spin 0 on k sites."""
    n = 1 << k
    f = np.zeros(n)
    for _ in range(12):                          # random sums of dimer coverings span the singlets
        p, term = rng.permutation(k), np.ones(n) * rng.normal()
        s = np.arange(n)
        for a, b in p.reshape(-1, 2):
            u, v = s >> a & 1, s >> b & 1
            term = term * np.where(u == v, 0, np.where(u == 0, 1, -1))
        f += term
    return f / np.linalg.norm(f)


def state(points, rng, size, scattered):
    """Clusters of `size` sites, packed into bytes of up to eight sites; returns site -> bit and the table of means."""
    n = len(points)
    w = 4 if size == 8 else 2                   # compact clusters: blocks of 4 x 2 or 2 x 2 or 2 x 1 sites in rows of the cell
    order = rng.permutation(n) if scattered else np.array(sorted(range(n), key=lambda i: (points[i][1] // 2, points[i][0] // w, points[i][1], points[i][0])))
    bit, tab, c, at = np.zeros(n, np.int32), np.zeros((24, 1 << 16)), 0, 0
    while at < n:
        k = min(8, n - at)
        bit[order[at:at + k]] = 8 * c + np.arange(k)
        f, left = np.ones(1), k
        while left:
            m = min(size, left)
            f = np.kron(singlet(m, rng), f)
            left -= m
        C.table(k, ptr(f), ptr(tab[c]))
        at += k; c += 1
    assert c <= 24
    return bit, tab


def state_torus(P, rng, index, near):
    """A product state that a sublattice of translations leaves alone: one cluster of `index` sites, one site from each class, chosen
    anywhere (near: within a few sites, so that bonds count), and its translates by (sx, 0) and (0, sy)."""
    sx, sy = 2, index // 2
    assert P % sx == 0 and P % sy == 0
    far = 2 if near else P
    home = [((x + sx * rng.integers(far)) % P, (y + sy * rng.integers(far)) % P) for x in range(sx) for y in range(sy)]
    home = [home[i] for i in rng.permutation(index)]
    f, per, bit, c = singlet(index, rng), 8 // index, np.zeros(P * P, np.int32), 0
    tab = np.zeros((24, 1 << 16))
    for u in range(0, P, sx):
        for v in range(0, P, sy):
            for i, (x, y) in enumerate(home): bit[(x + u) % P * P + (y + v) % P] = 8 * (c // per) + index * (c % per) + i
            c += 1
    left = c
    for byte in range((c + per - 1) // per):
        k = min(per, left); left -= k
        g = np.ones(1)
        for _ in range(k): g = np.kron(f, g)
        C.table(k * index, ptr(g), ptr(tab[byte]))
    assert sorted(set(bit)) == sorted(bit)
    return bit, tab, (sx, sy)


def pad(sites):
    return np.array([tuple(s) + (-1,) * (5 - len(s)) for s in sites], dtype=np.int32)


def coefficients(b, nc, key):
    """C[i, j, r] so that sum over parts of (star/nc) tr(Z G) = Re sum C[i,j,r] <O_i' T_r O_j>."""
    n = len(b["ops"])
    M = np.zeros((n, n, b["phase"].shape[1]), dtype=complex)
    for k, star, W, Z in zip(b["at"], b["star"], b["W"], b[key]):
        M[:, :, k] += star / nc * (W.conj() @ ((Z + Z.T) / 2) @ W.T)
    full = np.einsum("ijk,rk->ijr", M, b["phase"], optimize=True)
    return full * np.outer(b["scale"], b["scale"])[:, :, None]


if __name__ == "__main__":
    t0 = time.time()
    D = pickle.load(open(sys.argv[1], "rb"))
    many, seed = int(sys.argv[2]) if len(sys.argv) > 2 else 4, int(sys.argv[3]) if len(sys.argv) > 3 else 1
    J2, wrong = Fraction(D["J2"]), sys.argv[4] if len(sys.argv) > 4 else ""
    if wrong == "j2": J2 += Fraction(1, 1000)
    if wrong == "lam": D["lam"][abs(D["lam"]).argmax()] *= 1.01
    if wrong == "z":
        Z = D["blocks"][0]["Zm"][0]
        i, j = np.unravel_index(abs(np.triu(Z, 1)).argmax(), Z.shape)
        Z[i, j] = Z[j, i] = 1.01 * Z[i, j]
    points = [tuple(map(int, p)) for p in D["points"]]
    pairs, group = lattice(D["kind"], D["size"], points, J2)
    load(len(points))
    N, trans, nc = len(points), np.array(D["trans"], dtype=np.int32), len(D["trans"])
    # what positivity of G needs: the T_r are symmetries that form a group, and the phases are its characters
    mine = {tuple(g) for g in group}
    assert all(tuple(t) in mine for t in trans)
    where = {tuple(t): r for r, t in enumerate(trans)}
    for b in D["blocks"]:
        for r, s in itertools.product(range(nc), repeat=2):
            assert abs(b["phase"][where[tuple(trans[r][trans[s]])]] - b["phase"][r] * b["phase"][s]).max() < 1e-12
        assert (np.array(b["star"]) > 0).all() and (np.array(b["scale"]) > 0).all()
    unit = D["unit"]
    HP = [(a, c, float(J * unit)) for (a, c), J in pairs.items() if J]
    assert wrong or all(float(x[2]).is_integer() for x in HP)
    # own positivity check and own floor from the matched matrices: Zm + d >= 0, so sum tr(Zm G) >= - sum d tr G
    lam, pay, shown = np.array(D["lam"]), {}, []
    ends, J = np.array([(a, c) for a, c, _ in HP], np.int32), np.array([j for *_, j in HP])
    for b in D["blocks"]:
        shown.append(np.array([np.linalg.eigvalsh((Z + Z.T) / 2)[0] for Z in b["Zm"]]))
        print(f"block kind {b['kind']}: {len(b['ops'])} operators, parts {[len(z) for z in b['Zm']]}, least eigenvalue {shown[-1].min():.2e}")
        assert abs(sum({k: s for k, s in zip(b["at"], b["star"])}.values()) - nc) < 1e-12
        for W in b["W"]: assert abs(W.conj().T @ W - np.eye(W.shape[1])).max() < 1e-12
    for way in ("part", "block"):
        terms = [[], [], [], [], [], []]
        for b, least in zip(D["blocks"], shown):
            d = np.maximum(-least, 0) + 1e-13 * np.array([len(Z) * abs(Z).max() for Z in b["Zm"]])
            if way == "block": d[:] = d.max()
            total = np.zeros((len(b["ops"]), len(b["ops"]), nc))
            for k, star, W, x in zip(b["at"], b["star"], b["W"], d):
                total += star / nc * x * ((W.conj() @ W.T)[:, :, None] * b["phase"][:, k][None, None]).real
            total *= np.outer(b["scale"], b["scale"])[:, :, None]
            i, j, r = np.nonzero(abs(total) > 1e-22)
            ty, si = np.array([t for t, _ in b["ops"]], np.int32), pad([s for _, s in b["ops"]])
            moved = np.where(si[j] < 0, -1, trans[r[:, None], np.maximum(si[j], 0)])
            for x, y in zip(terms, (np.full(len(i), int(b["kind"]), np.int32), ty[i], si[i], ty[j], moved.astype(np.int32), total[i, j, r])): x.append(y)
        kd, ti, s1, tj, s2, co = (np.ascontiguousarray(np.concatenate(x)) for x in terms)
        rest, count = ctypes.c_double(), ctypes.c_long()
        constant = C.words_bound(len(kd), ptr(kd), ptr(ti), ptr(s1), ptr(tj), ptr(s2), ptr(co), N, len(group), ptr(group), len(J), ptr(ends), ptr(J),
                                 ctypes.byref(rest), ctypes.byref(count))
        pay[way] = constant + rest.value
        print(f"one lift per {way}: constant {constant:.3e}, {count.value} word classes {rest.value:.3e}, payment {pay[way]:.3e}")
    own = D["r0_matched"] - min(pay.values()) - D["pay_matched"] - sum(D["free_matched"])
    print(f"{D['kind']} {D['size']} J2 = {D['J2']}: N = {N}, value {D['r0_matched']:.9f}; own floor {own:.9f}; claimed {D['claimed']:.9f}; own - claimed {own - D['claimed']:+.1e}", flush=True)
    coef = {key: [coefficients(b, nc, key) for b in D["blocks"]] for key in ("Zm", "Zr")}
    for i, c in enumerate(coef["Zm"]):
        print(f"block {i}: largest |imaginary coefficient| {abs(c.imag).max():.1e}, largest real {abs(c.real).max():.1e}")
    et, es = np.array([8 if len(s) == 5 else 5 for s in D["equalities"]], np.int32), pad(D["equalities"])
    rng = np.random.default_rng(seed)
    for trial in range(min(many, 1) if D["kind"] == "torus" and N == 144 else many):       # the 12 x 12 torus takes minutes per state
        size, scattered = [(8, True), (2, True), (8, False), (4, True), (6, True), (2, False), (4, False), (8, True)][trial % 8]
        if D["kind"] == "torus":
            assert points == [(x, y) for x in range(int(N**.5)) for y in range(int(N**.5))]
            size, scattered = 8 if N == 64 else 4, True         # 4 sites: fewer symmetries left to average over
            bit, tab, (sx, sy) = state_torus(int(N**.5), rng, size, trial % 2 == 0)
            # each symmetry is a translation after a point operation; site 0 is the origin, so its image names the translation
            keep = [i for i, g in enumerate(group) if points[g[0]][0] < sx and points[g[0]][1] < sy]
            assert len(keep) == 8 * sx * sy
        else:
            bit, tab = state(points, rng, size, scattered)
            keep = range(len(group))
        q = np.array([bit[g] for g in group[keep]], dtype=np.int32)
        ends = np.array([(bit[a], bit[c]) for a, c, _ in HP], np.int32)
        energy = sum(j * C.bond(int(a), int(c), ptr(tab)) for (a, c), j in zip(ends, J)) / 4 / unit / N
        sos, final, V0 = [], [], []
        for b, cm, cr in zip(D["blocks"], coef["Zm"], coef["Zr"]):
            n = len(b["ops"])
            V = np.empty((n, n, nc))
            ty, si = np.array([t for t, _ in b["ops"]], np.int32), pad([s for _, s in b["ops"]])
            imag = C.gram(int(b["kind"]), n, ptr(ty), ptr(si), nc, ptr(trans), N, len(q), ptr(q), len(J), ptr(ends), ptr(J), ptr(tab), ptr(V))
            assert imag < 1e-9
            sos.append((cm.real * V).sum()); final.append((cr.real * V).sum()); V0.append(V)
        eq = np.empty(len(et))
        C.stationary(len(et), ptr(et), ptr(es), N, len(q), ptr(q), len(J), ptr(ends), ptr(J), ptr(tab), ptr(eq))
        right = D["r0_matched"] + sum(sos) + lam @ eq
        line = f"state {trial}: {'near' if D["kind"] == "torus" and trial % 2 == 0 else 'scattered' if scattered else 'compact'} clusters of {size}: E/N {energy:+.6f}, squares {['%+.5f' % x for x in sos]}, equalities {lam @ eq:+.5f}, E/N - r0 - rest = {energy - right:+.2e}"
        if trial == 0:            # does the test see errors? change one number at a time
            b = D["blocks"][0]
            i, j = np.unravel_index(abs(coef["Zm"][0][:, :, 0].real * V0[0][:, :, 0]).argmax(), V0[0].shape[:2])
            line += f"\n   largest multiplier {abs(lam).max():.1e}, largest <[H,A]> {abs(eq).max():.1e}; control: one coefficient of 2.5% off moves it by {0.025 * coef['Zm'][0][i, j, 0].real * V0[0][i, j, 0]:+.1e};"
            line += f" one multiplier 1% off by {0.01 * abs(lam * eq).max():.1e}; energy with J2 bonds 1% off by {0.01 * abs(sum(j * C.bond(int(a), int(c), ptr(tab)) for (a, c), j in zip(ends, J) if j != unit)) / 4 / unit / N:.1e}"
        print(line, f"| final matrices: r0 {D['r0_final']:.7f}, E/N - r0 - rest {energy - D['r0_final'] - sum(final) - lam @ eq:+.2e} (allowance {D['claimed'] - D['r0_final']:+.2e})", flush=True)
    print("done in", round(time.time() - t0), "s")
