"""What do the soft changes of a state do?  python what.py STATE.npz[@avg] REMAIN.npz [SAMPLES] [MODES]
For the changes with the largest predicted gain (remain.py's output): the share of their variance that is explained by density waves, spin-density waves,
S^2 and pair distances, each alone and together (least squares on samples, scored on the other half)"""

from shared import *

if __name__ == '__main__':
    f, rem = sys.argv[1:3]
    ns, top = int(sys.argv[3]) if len(sys.argv) > 3 else 16384, int(sys.argv[4]) if len(sys.argv) > 4 else 8
    s, p = load(f)
    c = make_cfg(**json.loads(str(s['cfg'])))
    E, keys, n, nd = Engine(c, p), [str(k) for k in s['keys']], 4096, c.n - c.nup
    r = np.load(rem)
    gain = r['gm'] ** 2 / np.maximum(r['w'], 0.05 * r['unit'])
    o = np.argsort(-gain)[:top]
    V = (r['V'][:, o] / r['sc'][:, None]).astype(np.float32)
    x, mc, cap2 = s['x'][:n], float(s['mc']), 25 * (5 / c.rs) ** 1.55
    x, _ = E.sample(p, x, mc, 60, cap2, 3)
    m = np.stack(np.meshgrid(range(-5, 6), range(-5, 6), indexing='ij'), -1).reshape(-1, 2)
    m = m[(m[:, 0] > 0) | ((m[:, 0] == 0) & (m[:, 1] > 0))]
    m2 = (m**2).sum(1)
    shell = np.unique(m2)[:12]
    G, sp = 2 * np.pi / (c.L * c.rs) * m, np.where(np.arange(c.n) < c.nup, 1.0, -1.0)
    M, Q, C, Z, H = [], [], [], [], []
    for k in range(int(np.ceil(ns / n))):
        x, _ = E.sample(p, x, mc, 15, cap2, 50 + k)
        M.append(E.numbers(p, x, keys) @ V)
        X = x.reshape(n, c.n, 2)
        ph = np.exp(1j * X @ G.T)
        rho, sig = ph.sum(1), (ph * sp[None, :, None]).sum(1)
        C.append(np.stack([(abs(rho[:, m2 == v]) ** 2).mean(1) for v in shell], 1) / c.n)
        Z.append(np.stack([(abs(sig[:, m2 == v]) ** 2).mean(1) for v in shell], 1) / c.n)
        d = X[:, :, None] - X[:, None]
        box = c.L * c.rs
        d = np.sqrt(((d - box * np.round(d / box)) ** 2).sum(-1)) / c.rs
        iu = np.triu_indices(c.n, 1)
        like = sp[iu[0]] * sp[iu[1]] > 0
        edges = np.arange(0, c.L / 2 + 0.25, 0.25)
        H.append(
            np.concatenate([np.stack([((d[:, iu[0], iu[1]] >= a) & (d[:, iu[0], iu[1]] < a + 0.25) & t).sum(1) for a in edges], 1) for t in (like, ~like)], 1)
        )
        if nd == c.nup:
            l0, s0 = E.run(p, x, 0)[:2]
            q, j = np.full(n, float(nd)), np.arange(nd)
            for i in range(c.nup):
                y = np.repeat(x.reshape(n, 1, c.n, 2), nd, 1)
                y[:, j, i] = X[:, c.nup :]
                y[:, j, c.nup + j] = X[:, None, i]
                l, t = E.run(p, y.reshape(-1, 2 * c.n), 0)[:2]
                q -= (np.exp(l - np.repeat(l0, nd)) * t * np.repeat(s0, nd)).reshape(n, nd).sum(1)
            Q.append(np.clip(q, -60, 60)[:, None])
    M, C, Z, H = [np.concatenate(v).astype(float) for v in (M, C, Z, H)]
    M = np.clip(M, *np.percentile(M, [0.5, 99.5], axis=0))
    groups = {'density waves': C, 'spin waves': Z, 'pair distances': H}
    if Q:
        groups['S^2'] = np.concatenate(Q)
    groups['all'] = np.concatenate(list(groups.values()), 1)
    half = np.arange(len(M)) % 2 == 0
    print(f[-50:], 'share of the variance explained:')
    for i in range(top):
        t = []
        for g, A in groups.items():
            A = (A - A[half].mean(0)) / (A[half].std(0) + 1e-9)
            y = M[:, i] - M[half, i].mean()
            w = np.linalg.solve(A[half].T @ A[half] + 1e-3 * half.sum() * np.eye(A.shape[1]), A[half].T @ y[half])
            t.append('%s %.2f' % (g, 1 - ((y - A @ w)[~half] ** 2).sum() / ((y[~half] - y[~half].mean()) ** 2).sum()))
        best = []
        for g, A in (('n', C), ('s', Z)):
            cc = np.array([np.corrcoef(A[:, j], M[:, i])[0, 1] for j in range(A.shape[1])])
            j = np.argmax(abs(cc))
            best.append('%s%d %.2f' % (g, shell[j], cc[j]))
        print(
            'gain %.2f energy %.2f units: ' % (gain[o[i]] * 1e6 / c.n, r['w'][o[i]] / r['unit']),
            '; '.join(t),
            ' strongest single waves',
            ' '.join(best),
            flush=True,
        )
