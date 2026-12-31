"""obs.cpp on every 4x4 configuration with 2+2 electrons, against operators applied to the amplitude vector with Jordan-Wigner signs."""
import itertools, sys, numpy as np, cbf, obs, hubbf as H
rng = np.random.default_rng(3); nrm = rng.normal; L = 16; ok = True
def check(name, x, lim): global ok; ok &= bool(x < lim); print(f"{name}: {x:.2e} (limit {lim:g}) {'ok' if x < lim else 'FAIL'}", flush=True)
occ = [sum(1 << i for i in c) for c in itertools.combinations(range(L), 2)]; bits = np.array([[u | d << L for d in occ] for u in occ]).ravel(); index = {int(b): k for k, b in enumerate(bits)}
conf = np.array([[(b >> i & 1) + 2 * (b >> (L + i) & 1) for i in range(L)] for b in bits], np.int8); g = cbf.Geo(4, 4, 4, 0, 2); sy = lambda: (lambda a: .1 * (a + a.T))(nrm(size=(L, L)))
st = cbf.State(g, 4, nrm(size=(2 * L, 4)), nrm(size=g.KB), f0=.4 * nrm(size=1024), fm=.4 * nrm(size=1024), hop=.3 * nrm(size=(4, 4, 4)), kap=.4 * nrm(size=(5, 2, 4)), ja=.2 * nrm(size=1024), prof=nrm(size=L), w=sy(), u=sy(), v=sy())
_, l, sg, _, _ = st.evaluate(conf, eloc=False); psi = sg * np.exp(l - l.max())
def ap(b, ops):                                               # string of (creation?, orbital), rightmost first; sign and state, or None
    s = 1
    for cr, c in reversed(ops):
        c = int(c)
        if (b >> c & 1) == cr: return 0, 0
        s *= (-1) ** bin(b & ((1 << c) - 1)).count("1"); b ^= 1 << c
    return s, b
def local(ops, z): b = int(bits[z]); s, t = ap(b, ops); return s * psi[index[t]] / psi[z] if s else 0.0     # <x| O+ |x'> real, so the transposed string on x
dg = lambda ops: [(1 - c, o) for c, o in reversed(ops)]; pick = rng.choice(len(conf), 60, p=psi ** 2 / (psi @ psi)); x = conf[pick].copy(); rel = lambda a, b: np.abs(a - b).max() / np.abs(b).max()
pr = np.array([(a, b) for a in range(L) for b in range(L) if a != b])
f = obs.flip(st, x, pr); e = np.array([[.5 * sum(local(dg([(1, a + s * L), (0, a + (1 - s) * L), (1, b + (1 - s) * L), (0, b + s * L)]), z) for s in (0, 1)) for a, b in pr] for z in pick]); check("spin exchange", rel(f, e), 1e-5)
f = obs.green(st, x, pr); e = np.array([[[local(dg([(1, a + s * L), (0, b + s * L)]), z) for s in (0, 1)] for a, b in pr] for z in pick]); check("one-body", rel(f, e), 1e-5)
nn = g.nn; f = obs.bond(st, x); e = np.array([[[sum(local([(1, i + s * L), (0, j + s * L)], z) + local([(1, j + s * L), (0, i + s * L)], z) for s in (0, 1)) for j in nn[i, [0, 2]]] for i in range(L)] for z in pick]); check("bonds", rel(f, e), 1e-5)
x1 = x[:3].copy(); n = 200000; r = H.seeds(3, 5); idd, o = obs.pair(st, x1, r, n, np.ones((L, L)))
for q in range(3):                                             # every (k, beta, i, alpha): the weighted sample mean against the exact element
    z = pick[q]; got = np.zeros((L, 4, L, 4)); cnt = np.zeros((L, 4, L)); k, b, i = idd[q].T; np.add.at(got, (k, b, i), o[q]); np.add.at(cnt, (k, b, i), 1); m = cnt > 0; bad = 0; mx = 0
    for kk, bb, ii in np.argwhere(m):
        l_ = nn[kk, bb]; v = [local([(1, ii), (0, kk), (1, nn[ii, a] + L), (0, l_ + L)], z) for a in range(4)]; w = got[kk, bb, ii] / cnt[kk, bb, ii]; mx = max(mx, np.abs(v).max())
        nk = sum(1 for k2 in range(L) for b2 in range(4) if x1[q, k2] & 1 and x1[q, nn[k2, b2]] & 2); nt = sum(1 for i2 in range(L) if not x1[q, i2] & 1); bad = max(bad, np.abs(w / (nk * nt) - v).max())
    check(f"pair transfer, sample {q}, {m.sum()} transfers", bad / mx, 1e-5)
print("ALL OK" if ok else "FAILED"); sys.exit(not ok)
