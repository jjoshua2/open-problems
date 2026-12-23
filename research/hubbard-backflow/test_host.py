"""host_state.py driven like the verifier drives it, against from-scratch amplitudes and NetKet's local energies."""
import sys, time, numpy as np, netket as nk, pbf, hubbf as H, host_state
f = sys.argv[1]; st, d = pbf.load(f); lp = host_state.build(f); g = st.geo; L = g.L; rng = np.random.default_rng(1); nc = 64
x = d["x"][:nc].copy() if "x" in d else H.random_conf(g.lat, nc, *st.N, 1); st.run(x, H.seeds(nc, 1), seeded=False, burn=20, eloc=False)
to = lambda c: np.concatenate([(c >> 1) & 1, c & 1], 1).astype(np.int8); ref = lambda c: (lambda r: (r[1], r[2]))(st.evaluate(c, eloc=False)); cur = x.copy(); l = np.real(lp(to(cur))); worst = ws = 0; t = 0; na = 0
for k in range(int(sys.argv[2])):
    y = cur.copy()
    for z in range(nc):
        i = rng.integers(L); j = g.nn[i, rng.integers(4)] if rng.random() < .75 else rng.integers(L)
        if rng.random() < .75: b = 1 + rng.integers(2); 
        else: b = 3
        m = (y[z, i] ^ y[z, j]) & b; y[z, i] ^= m; y[z, j] ^= m
    t0 = time.time(); v = lp(to(y)); t += time.time() - t0
    if k % 40 == 0: r, s = ref(y); ok = np.isfinite(r); worst = max(worst, abs(v.real - r)[ok].max()); ws += (np.exp(1j * v.imag).real * s < 0)[ok].sum()
    acc = np.log(rng.random(nc)) < 2 * (v.real - l); cur[acc] = y[acc]; l[acc] = v.real[acc]; na += acc.mean()
print("chains: max |d log psi|", worst, "sign errors", ws, "ms per batch of 64", 1e3 * t / k, "accepted", na / k, "from scratch, steps, near", lp.stats())
hi = nk.hilbert.SpinOrbitalFermions(L, s=1/2, n_fermions_per_spin=(st.N[1], st.N[0])); gr = nk.graph.Graph(edges=[(i, int(g.nn[i, q])) for i in range(L) for q in range(4) if i < g.nn[i, q]]); ham = nk.operator.FermiHubbardJax(hi, t=1.0, U=8.0, graph=gr)
n = 16; X = to(cur[:n]); xp, me = map(np.asarray, ham.get_conn_padded(X)); print("connected", xp.shape); t0 = time.time(); l1 = lp(xp.reshape(-1, 2 * L)).reshape(xp.shape[:2]); dt = time.time() - t0; e = (me * np.exp(l1 - lp(X)[:, None])).sum(1); e2 = st.evaluate(cur[:n])[0]
print("local energy: max diff", np.abs(e - e2).max(), "us per amplitude", 1e6 * dt / xp.shape[0] / xp.shape[1], lp.stats())
