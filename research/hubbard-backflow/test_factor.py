"""factor.py on 4x4 with 2+2 electrons: local energies of the multiplied state against the full matrix, and the direct sampler against the exact distribution."""
import itertools, numpy as np, cbf, factor as fa, hubbf as H
rng = np.random.default_rng(4); nrm = rng.normal; L = 16; g = cbf.Geo(4, 4, 4, 0, 2); occ = [sum(1 << i for i in c) for c in itertools.combinations(range(L), 2)]; conf = np.array([[(u >> i & 1) + 2 * (d >> i & 1) for i in range(L)] for u in occ for d in occ], np.int8); key = lambda X: X.astype(np.int64) @ 4 ** np.arange(L); order = np.argsort(key(conf)); ks = key(conf)[order]
st = cbf.State(g, 4, nrm(size=(32, 4)), nrm(size=g.KB), f0=.4 * nrm(size=1024), fm=.4 * nrm(size=1024), hop=.3 * nrm(size=(4, 4, 4)), kap=.4 * nrm(size=(5, 2, 4)), ja=.2 * nrm(size=1024), prof=nrm(size=L), t2=-.35)
e, r, l, s = fa.local(st, conf); psi = s * np.exp(l); w = psi ** 2 / (psi @ psi); m = w @ e; q = 1.5 * np.median(r); t = .05; Psi = psi * fa.factor(e, r, m, q, t); pick = rng.choice(len(conf), 60, p=w); E, _ = fa.energies(fa.table(st, conf[pick]), m, q, t); ref = []; rr = []
for i in pick: Y, h = fa.moves(st, conf[i]); j = order[np.searchsorted(ks, key(Y))]; ref.append(st.U * (conf[i] == 3).sum() + h @ Psi[j] / Psi[i]); rr.append(((h * psi[j] / psi[i]) ** 2).sum())
ok = True
def check(n, x, lim): global ok; ok &= bool(x < lim); print(f"{n}: {x:.2e} (limit {lim:g}) {'ok' if x < lim else 'FAIL'}")
check("local energy of the multiplied state", np.max(np.abs(E / np.array(ref) - 1)), 1e-7); check("R", np.max(np.abs(np.array(rr) / r[pick] - 1)), 1e-7)
W = Psi ** 2 / (Psi @ Psi); n = 40000; x = conf[rng.choice(len(conf), n, p=W)].copy(); X, acc = fa.direct(st, x, H.seeds(n, 3), m, q, t, 1, k=2, burn=3); c = np.bincount(order[np.searchsorted(ks, key(X[0]))], minlength=len(conf)); big = W * n > 10; check(f"direct sampler keeps the exact distribution, chi2/dof (acceptance {acc:.2f})", (((c - W * n) ** 2) / (W * n))[big].mean(), 1.3)
print("ALL OK" if ok else "FAILED"); raise SystemExit(not ok)
