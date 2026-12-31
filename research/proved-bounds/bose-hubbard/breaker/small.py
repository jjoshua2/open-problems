"""Exact test on the 3 x 3 torus with 9 bosons (24310 states, nothing cut off).

make: the author's solver proposes a certificate for this cell (search only; saved in /tmp in the author's format).
test: own.py proves its floor; an exact diagonalisation written here gives the ground state; both sides of the identity are evaluated on it.

    python3 small.py make 16.8 ; python3 export.py L3_U16.8 ; python3 small.py test 16.8
"""
import itertools, json, os, sys
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True


def make(U):
    sys.path.insert(0, os.path.dirname(HERE))
    import relax, operators
    from solve import Solver
    options = dict(dressed=2, two=1, pairs=1, double=1, wrap=True)
    T = operators.build(3, log=lambda *a, **k: None, **options)
    P = relax.Problem(T, U, operators.guess(T.A, U))
    S = Solver(P, 1.0)
    S.run(200, every=200); S.change(0.1); S.run(400, every=400)
    _, zeta, lam, tau, _ = S.lifted(*S.polish(*S.result(), 100))
    np.savez_compressed(f"/tmp/bose_small_L3_U{U:g}.npz", lam=lam, tau=tau[:P.sums.shape[0]] * P.sums_factor,
                        meta=json.dumps(dict(U=U, L=3, operators=options)), **{f"z{i}": z * f for i, (z, f) in enumerate(zip(zeta, P.factor))})


class Sector:
    """All ways to put n bosons on 9 sites."""
    known = {}

    def __new__(cls, n):
        if n not in cls.known:
            s = super().__new__(cls)
            rows = [()]
            for site in range(9):
                rows = [r + (k,) for r in rows for k in (range(n - sum(r) + 1) if site < 8 else (n - sum(r),))]
            s.occ = np.array(rows)
            s.code = s.occ @ 16 ** np.arange(9)[::-1]
            assert (np.diff(s.code) > 0).all()
            cls.known[n] = s
        return cls.known[n]


def act(m, site, psi, n):
    """One-site matrix m (acts on occupations 0..15) on a vector of the sector with n bosons; returns vector and new number."""
    s = Sector(n)
    q = {int(a - b) for a, b in zip(*np.nonzero(m))}
    assert len(q) == 1
    q = q.pop()
    k = s.occ[:, site]
    ok = (k + q >= 0)
    amp = np.zeros(len(k)); amp[ok] = m[k[ok] + q, k[ok]]
    hit = np.nonzero(amp)[0]
    to = Sector(n + q)
    out = np.zeros(len(to.code))
    out[np.searchsorted(to.code, s.code[hit] + q * 16 ** (8 - site))] = amp[hit] * psi[hit]
    return out, n + q


def test(U):
    import scipy.sparse as sp, scipy.sparse.linalg as sla
    import own
    cell = f"L3_U{U:g}"
    s = Sector(9)
    site = lambda x, y: (x % 3) * 3 + y % 3
    H = sp.diags((U / 2 * s.occ * (s.occ - 1)).sum(1)).tocsr()
    for x, y in itertools.product(range(3), repeat=2):
        for i, j in ((site(x, y), site(x + 1, y)), (site(x, y), site(x, y + 1))):
            hit = np.nonzero(s.occ[:, j] > 0)[0]
            to = np.searchsorted(s.code, s.code[hit] + 16 ** (8 - i) - 16 ** (8 - j))
            K = sp.csr_matrix((-np.sqrt(s.occ[hit, j] * (s.occ[hit, i] + 1.0)), (to, hit)), shape=H.shape)
            H = H + K + K.T
    E, v = sla.eigsh(H, k=1, which="SA", tol=1e-13)
    psi = v[:, 0] * np.sign(v[:, 0].sum())
    assert psi.min() > 0
    E = E[0] / 9
    bound, code, r = own.floor(cell)
    print(f"U={U:g}: exact energy per site {E:.9f}, least amplitude {psi.min():.1e}, floor {bound:.9f}, below by {E-bound:.2e} ({100*(E-bound)/abs(E):.2f}%)", flush=True)
    assert bound < E
    d, info, ops = own.load(cell)
    mats = [m.astype(float) for m in own.MATS]

    def product(letters):
        p, n = psi, 9
        for x, y, l in sorted(letters, key=lambda o: "EQRB".find(o[2][0]) if o[2] != "Bd" else 9):
            p, n = act(mats[own.CODE[l]], site(x, y), p, n)
        return p
    adj = lambda l: own.LETTERS[own.ADJ[own.CODE[l]]]
    parts = []
    for a, o in enumerate(ops):
        left = np.array([product(w) for w in o])
        total = 0.0
        for x, y in itertools.product(range(3), repeat=2):
            right = np.array([product([(p + x, q + y, l) for p, q, l in w]) for w in o])
            total += (d[f"Z{a}"][:, :, x, y] * (left @ right.T)).sum()
        if info["one"] == a: total += d["corner"][0] / 9 + 2 * d["side"] @ (left @ psi)
        parts.append(total)
    tau = 0.0
    for t, (a, i, j, x, y) in zip(d["tau"], d["tau_at"]):
        tau += t * product(ops[a][i]) @ product([(p + x, q + y, l) for p, q, l in ops[a][j]])
    names = [own.decode(c) for c in code]
    y = np.array([product([(p, q, adj(l)) for p, q, l in w[:2]]) @ product(w[2:]) if w else 1.0 for w in names])
    prob = psi ** 2
    pot = (s.occ * (s.occ - 1) / 2).sum(1) @ prob / 9
    low = np.where(s.occ > 3, 1.5 * s.occ, s.occ * (s.occ - 1) / 2).sum(1) @ prob / 9
    left, right = E - U * pot + U * low - float(r[0]), sum(parts) + tau + r[1:].astype(float) @ y[1:]
    single = [names.index([(0, 0, x)]) for x in ("E22", "E33", "R")]
    price = np.array([own.price(c) for c in code]) @ np.append(y[single], 1)
    print(f"   identity on the exact ground state: {left:.12f} = {right:.12f}, off by {left-right:.1e}; squares {np.round(parts, 7)}, positive entries {tau:.1e}; "
          f"moments {y.min():.1e} to {y.max():.4f}; least margin of the prices {(price[1:]-y[1:]).min():.1e}", flush=True)
    assert abs(left - right) < 1e-10 and y.min() > -1e-13 and y.max() < 1 + 1e-12 and (price[1:] - y[1:]).min() > -1e-12


if __name__ == "__main__":
    {"make": make, "test": test}[sys.argv[1]](float(sys.argv[2]))
