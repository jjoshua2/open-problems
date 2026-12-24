"""Pair states fitted through their band Hamiltonian, so one set of numbers serves every box.
H(k) = [[x, d], [d, -x]] on the 16-site cubic cell, x (hopping) and d (pairing) real, symmetric, between sites closer than R, on-site terms included.  The upper N levels are filled: f = V inv(U).
python3 bandfit.py start.npz box R rate steps samples seconds seed out.npz     start: a saved pair state (any box) or a file written by this script.   python3 bandfit.py test"""
import sys, os, time, numpy as np, wide, pair, opt, carry, compact, bandcarry, signsearch
class Band:
    def __init__(s, B, R):
        s.B = B; N = B.N; s.N = N; key = [tuple(np.rint((q - np.floor(q + 1e-7)) * 8).astype(int)) for q in B.pos]; u = sorted(set(key)); s.al = np.array([u.index(q) for q in key]); s.cell = np.floor(B.pos + 1e-7); s.rep = np.array([np.nonzero((s.al == a) & (np.abs(s.cell).sum(1) == np.abs(s.cell[s.al == a]).sum(1).min()))[0][0] for a in range(16)])
        s.apos = np.array(u) / 8.; m = np.array(np.meshgrid(*[range(-4, 5)] * 3)).reshape(3, -1).T @ B.Li.T; s.k = np.unique(np.round(m - np.floor(m + 1e-7), 6), axis=0); assert len(s.k) == N // 16, len(s.k)
        s.full = signsearch.cubic(B); s.Kf = s.full.max() + 1; first = {}
        for a in range(16):
            for j in range(N): first.setdefault(s.full[s.rep[a], j], (a, j))
        s.rows = np.array([first[c] for c in range(s.Kf)])
        g = {}      # hopping classes: (a, b, displacement) both ways round
        for a in range(16):
            for b in range(16):
                for c in np.array(np.meshgrid(*[range(-2, 3)] * 3)).reshape(3, -1).T:
                    d = s.apos[b] + c - s.apos[a]
                    if np.linalg.norm(d) < R: g.setdefault(min((a, b, *c), (b, a, *(-c))), None)
        s.par = sorted(g); s.n = len(s.par); P = np.exp(2j * np.pi * s.k @ np.array([q[2:] for q in s.par]).T); s.M = np.zeros((s.n, len(s.k), 16, 16), np.complex64)
        for p, (a, b, *c) in enumerate(s.par):
            s.M[p, :, a, b] += P[:, p]
            if (a, b, *c) != (b, a, *(-np.array(c))): s.M[p, :, b, a] += P[:, p].conj()
    def ham(s, v): x = np.tensordot(v[:s.n], s.M, 1); d = np.tensordot(v[s.n:], s.M, 1); return np.concatenate([np.concatenate([x, d], 2), np.concatenate([d, -x], 2)], 1).astype(complex)
    def f(s, v, jac=False):
        e, w = np.linalg.eigh(s.ham(v)); O, E = w[:, :, 16:], w[:, :, :16]; U, V = O[:, :16], O[:, 16:]; Ui = np.linalg.inv(U); fk = V @ Ui; s.gap = (e[:, 16] - e[:, 15]).min()
        a, j = s.rows.T; ph = np.exp(-2j * np.pi * (s.cell[j] - s.cell[s.rep[a]]) @ s.k.T) / len(s.k); real = lambda q: np.einsum("ck,kc->c", ph, q[:, a, s.al[j]]).real; F = real(fk)
        if not jac: return F
        L = -fk @ E[:, :16] + E[:, 16:]; D = 1 / (e[:, None, 16:] - e[:, :16, None]); EU, EV = E[:, :16].conj().transpose(0, 2, 1), E[:, 16:].conj().transpose(0, 2, 1); J = np.empty((s.Kf, 2 * s.n))
        for p in range(s.n):
            M = s.M[p].astype(complex)
            for q, X in ((p, EU @ M @ U - EV @ M @ V), (p + s.n, EU @ M @ V + EV @ M @ U)): J[:, q] = real(L @ (X * D) @ Ui)
        return F, J
    def matrix(s, F): f = F[s.full]; np.fill_diagonal(f, 0); return np.ascontiguousarray(f)
    def read(s, m, A):
        """numbers of a translation-invariant matrix m on box A, by position and displacement"""
        return np.array([m[A.ix[A.key(s.apos[a])], A.ix[A.key(s.apos[b] + np.array(c))]] for a, b, *c in s.par])
def load(path, H):
    z = np.load(path)
    if "par" in z: old = {tuple(p): i for i, p in enumerate(z["par"])}; v = z["v"]; n = len(old); return np.array([v[old[p] + k * n] if p in old else 0. for k in (0, 1) for p in H.par])
    A = wide.Box(str(z["box"])); f = z["f"].astype(float); np.fill_diagonal(f, 0); f, *q = bandcarry.balance(A, f); a, b = bandcarry.band(f); return np.concatenate([H.read(a, A), H.read(b, A)])
def fit(H, v, steps, S, rate, seed, maxt, x, eps=float(os.environ.get('EPS', 1e-2)), chains=16):
    c = pair.Cell(H.N, H.B.b, 1., np.zeros((H.N, H.N))); one = np.ones(H.N**2); hist = []; H.gaps = []; avg = []; t0 = time.time()
    for it in range(steps):
        F, J = H.f(v, True); q = np.abs(F).max(); c.f = H.matrix(F / q); x, o, a, xs = c.run(x, pair.HOST, 1000 * seed + it, 40 if it == 0 else 4, S // chains, 2, 0); e = o[..., 0].ravel(); X = np.ascontiguousarray(xs.reshape(-1, H.N)); O = np.empty((len(X), H.Kf)); pair._l.derivs(H.N, c.f, H.Kf, np.ascontiguousarray(H.full.ravel()), one, len(X), X, O)
        ok = np.abs(e - np.median(e)) < 20 * np.median(np.abs(e - np.median(e))) + 1e-9; hist.append(e.mean() / H.N); dv = opt.sr(O[ok] @ (J / q), e[ok], rate, eps); g0 = H.gap; m = np.abs(v).max(); dv *= min(1, .02 * m / np.abs(dv).max())      # no number moves by more than 2% of the largest
        while True:      # nor may the gap halve in one step
            H.f(v + dv)
            if H.gap > .5 * g0 or np.abs(dv).max() < 1e-6 * m: break
            dv /= 2
        v = v + dv; avg.append(v); H.gaps.append(H.gap / m)
        if time.time() - t0 > maxt: break
    return np.mean(avg[-max(1, len(avg) // 4):], 0), x, hist
def save(path, H, v, x, hist): F = H.f(v); np.savez_compressed(path, f=H.matrix(F / np.abs(F).max()), v=v, par=np.array(H.par), x=x, hist=hist, box=H.B.name, kind="pyrochlore-cubic" if H.B.cubic else "pyrochlore", ext=np.array(H.B.ext))
def box(name): B = wide.Box(name); B.name = name; return B
if __name__ == "__main__" and sys.argv[1] == "test":
    r = np.random.default_rng(0)
    for name in ("c2x2x2", "4x4x4"):
        H = Band(box(name), .62); v = np.concatenate([r.standard_normal(H.n), r.standard_normal(H.n)]); F, J = H.f(v, True); p = r.standard_normal(len(v)); h = 1e-5; dF = (H.f(v + h * p) - H.f(v - h * p)) / (2 * h); print(name, H.N, "sites", len(v), "numbers", H.Kf, "amplitudes; gradient error %.1e of %.1e" % (np.abs(dF - J @ p).max(), np.abs(dF).max()))
        a = np.zeros((H.N, H.N)); b = a.copy(); vv = [np.zeros((H.N, H.N)) for _ in (0, 1)]     # the same Hamiltonian built site by site
        for t in (0, 1):
            for k, (i, j, *c) in enumerate(H.par):
                for m in np.nonzero(H.al == i)[0]:
                    n = H.B.ix[H.B.key(H.B.pos[m] + H.apos[j] + np.array(c) - H.apos[i])]; vv[t][m, n] += v[k + t * H.n]
                    if (i, j, *c) != (j, i, *(-np.array(c))): vv[t][n, m] += v[k + t * H.n]
        g, _ = bandcarry.unband(*vv); np.fill_diagonal(g, 0); print("   against a site-by-site build: %.1e" % np.abs(g - H.matrix(F)).max())
elif __name__ == "__main__":
    start, name, R, rate, steps, S, maxt, seed, out = sys.argv[1], sys.argv[2], *map(float, sys.argv[3:5]), *map(int, sys.argv[5:7]), float(sys.argv[7]), int(sys.argv[8]), sys.argv[9]
    H = Band(box(name), R); v = load(start, H); z = np.load(start); x = z["x"] if str(z["box"]) == name else carry.start(box("c2x2x2"), H.B, np.random.default_rng(seed)); t0 = time.time()
    if steps: v, x, h = fit(H, v, steps, S, rate, seed, maxt, x); print('gap along the way', np.round(H.gaps[::max(1, len(H.gaps) // 8)], 3).tolist()); v = v / np.abs(v).max()
    else: F = H.f(v); c = pair.Cell(H.N, H.B.b, 1., H.matrix(F / np.abs(F).max())); x, o, _, _ = c.run(x, pair.HOST, seed, 80, S // 16, 2, 0, mode=0); e = pair.mean_se(o[..., 0]); h = [e[0] / H.N]; print("energy %.5f(%.5f)" % (e[0] / H.N, e[1] / H.N))
    F = H.f(v); save(out, H, v, x, h); print(name, H.N, "sites R", R, 2 * H.n, "numbers, gap %.3f" % H.gap, "first %.5f" % h[0], "quarters", " ".join("%.5f" % np.mean(q) for q in np.array_split(h, min(4, len(h)))), len(h), "steps", f"{time.time() - t0:.0f} s", flush=True)
