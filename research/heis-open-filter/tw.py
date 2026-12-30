from hw import *
rng = np.random.default_rng(1); r = rng.standard_normal
for L, V, nl in ((6, (4, 2), 2), (8, (4, 2), 3), (8, (8, 4), 2)):
    g = Geo(L); p = {k: .1 * r(z) for k, z in shapes(g, V, nl)}; p['B2'] /= 3; p['a'] *= .1; p['c2'] *= .3; st = State(g, V, nl, p); X = start(rng, 6, L); S = rng.integers(1, 2 ** 63, 6, dtype=np.uint64); st.sweep(X, S, 3); E = st.eloc(X); l0 = st.logpsi(X)
    P = {k: v.astype(float) for k, v in st.q.items()}
    def slow(x):
        xx = np.append(x, 0).astype(float); u = np.log(np.cosh(xx[g.n7] @ P['W'])); u0 = np.vstack([u, np.zeros(u.shape[1])]); h = np.tanh(P['b2'] + np.einsum('rkf,kf->rf', u0[g.n5], P['D2']) @ P['B2']); w = (x @ g.ep / 2 / g.N) ** 2 / .12; pw = w ** np.arange(4); o = (u @ (pw @ P['a'])).sum() + (h @ (pw @ P['c2'])).sum() + P['gl'] @ w ** np.arange(1, 6)
        if nl > 2: hh = np.vstack([h, np.zeros(h.shape[1])]); o += (np.tanh(P['b3'] + np.einsum('rkf,kf->rf', hh[g.n5], P['D3']) @ P['B3']) @ (pw @ P['c3'])).sum()
        J = P['J'][g.pair] * (1 - np.eye(g.N)); return o + .5 * x @ J @ x
    E2 = np.zeros(6)
    for z in range(6):
        l = slow(X[z].astype(float)); assert abs(l - l0[z]) < 1e-3, (l, l0[z])
        for i, j in g.bd:
            if X[z, i] == X[z, j]: E2[z] += .25
            else: y = X[z].astype(float); y[i], y[j] = y[j], y[i]; E2[z] += -.25 - .5 * np.exp(slow(y) - l)
    q = np.arange(g.N).reshape(L, L); sym = max(abs(st.logpsi(np.ascontiguousarray(X[:, t.ravel()])) - l0).max() for t in (np.rot90(q), q.T, q[::-1]))
    O = st.grads(X); v = r(st.np); v /= np.linalg.norm(v); v0 = st.v.copy(); h = 1e-2; st.set(v0 + h * v); lp = st.logpsi(X); st.set(v0 - h * v); lm = st.logpsi(X); print(L, V, nl, 'eloc relative', abs(E / E2 - 1).max(), 'grad', abs((lp - lm) / (2 * h) - O @ v).max(), abs(O @ v).max(), 'symmetry', sym, 'free', st.np, 'full', len(st.tie), flush=True)
