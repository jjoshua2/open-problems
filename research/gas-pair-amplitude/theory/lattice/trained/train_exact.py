"""trained conditioned-backflow state on 4x4, 5+5, trained on exact draws; psi on all configurations -> tr_U.npy.  ex.py U steps [init]"""
import sys, time, numpy as np, scipy.linalg as sl
sys.path.insert(0, '/home/user/open-problems/research/gas-pair-amplitude/theory/lattice')
import cbf, pbf, ed
U = float(sys.argv[1]); steps = int(sys.argv[2]); init = sys.argv[3] if len(sys.argv) > 3 else None
g = cbf.Geo(4, 4, 4, 0, 3); cls = cbf.classes(g, freeze=("fm", "O")); P = cls["n"]; ncls = P
X = (ed.occ[:, None, :] + 2 * ed.occ[ed.reps][None]).astype(np.int8).reshape(-1, 16)       # [A, rep] -> configuration
def psi(st):
    l = np.empty(len(X)); s = np.empty(len(X)); 
    for a in range(0, len(X), 200000): _, l[a:a + 200000], s[a:a + 200000], _, _ = st.evaluate(X[a:a + 200000], eloc=False)
    l[~np.isfinite(l)] = -1e9; m = (s * np.exp(l - l.max())).reshape(ed.C, ed.nr); return m / np.linalg.norm(m)
def start():
    d = dict(np.load(f"/mnt/project-files/hubbard-wide/response/pr8x8_50_U{'8' if U > 5 else '4'}.npz")); g8 = pbf.disp(8, 8, int(d["geo"][4])); dd = pbf.disp(4, 4, 3); b = np.zeros(15); k = {q: i for i, q in enumerate(dd)}
    for (x, y), v in zip(g8, d["b"]):
        if min(x, 8 - x) + min(y, 8 - y) <= 3: b[k[(x % 4, y % 4)]] += v
    I = np.eye(16)[:, :]; w8 = {}
    phi = np.zeros((32, 10)); xy = ed.xy; r = np.array([[1, 0], [0, 1]]); c = np.stack([np.ones(16)] + [f(np.pi / 2 * xy[:, a]) * 2 ** .5 for a in (0, 1) for f in (np.cos, np.sin)], 1) / 4; phi[:16, :5] = c; phi[16:, 5:] = c
    def pair(m):                                                     # by distance vector on 8x8, wrapped shells
        o = np.zeros((16, 16)); 
        for i in range(16):
            for j in range(16):
                dx, dy = (xy[j] - xy[i] + 2) % 4 - 2; o[i, j] = m[0, (dx % 8) + 8 * (dy % 8)]
        return (o + o.T) / 2
    return cbf.State(g, 10, phi, b, U=U, f0=d["f0"], hop=d["hop"], kap=d["kap"], ja=d["ja"], w=pair(d["w"]), u=pair(d["u"]), v=pair(d["v"]))
if __name__ == '__main__':
    st = cbf.load(init)[0] if init else start(); rng = np.random.default_rng(1); n = 20000; en = lambda m: float((m * ed.H(m, U)).sum())
    m = psi(st); E = en(m); lr = .1 * min(1, 8 / U); sh = 3e-3; print('start %.6f' % E, 'params', P, flush=True)
    for it in range(steps):
        i = rng.choice(m.size, n, p=(m ** 2).ravel() / (m ** 2).sum()); e, l, s, O, bad = st.evaluate(X[i], cls)
        O = O.astype(float); O -= O.mean(0); med = np.median(e); sc = np.percentile(abs(e - med), 90); ec = np.clip(e, med - 5 * sc, med + 5 * sc); f = O.T @ (ec - ec.mean()) / n; S = O.T @ O / n; dg = S.diagonal(); ok = False
        for tr in range(5):
            d = sl.solve(S + np.diag(sh * dg + sh / 10 * dg.mean()), f, assume_a='pos'); step = lr * d; q = (step @ S @ step) ** .5; step *= min(1, .15 / q); s2 = st.updated(cls, -step); m2 = psi(s2); E2 = en(m2)
            if E2 < E: ok = True; break
            lr /= 2; sh *= 2
        print(it + 1, 'E %.6f' % E2, 'lr %.3g shift %.2g |d| %.3g' % (lr, sh, q), flush=True)
        if ok: st, m, E = s2, m2, E2; lr = min(lr * 1.3, .3); sh = max(sh / 1.3, 1e-4); st.save('tr_%g.npz' % U); np.save('tr_%g.npy' % U, m)
        elif sh > 1: break
