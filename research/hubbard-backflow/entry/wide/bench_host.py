"""Time of the host state for what the verifier asks: Metropolis steps of 64 chains, and connected configurations of whole samples. bench_host.py state.npz"""
import os, sys, time, numpy as np
H0 = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(H0, "..", ".."), H0]; import cbf, hubbf as H, cbf_host_state
f = sys.argv[1]; st, _ = cbf.load(f); g = st.geo; L = g.L; psi = cbf_host_state.build(f); bits = lambda x: np.concatenate([x >> 1, x & 1], 1).astype(np.int8); rng = np.random.default_rng(1); nc = 64
x = H.random_conf(g.lat, nc, st.N // 2, st.N // 2, 5); st.run(x, H.seeds(nc, 5), burn=3, eloc=False); t = time.time(); lc = psi(bits(x)).real; print(f"first call {time.time() - t:.2f} s"); acc = 0; t = time.time(); n = 200
for k in range(n):
    y = x.copy(); b = 1 + rng.integers(2, size=nc); i = rng.integers(L, size=nc); j = g.nn[i, rng.integers(4, size=nc)]; r = np.arange(nc); ok = ((x[r, i] ^ x[r, j]) & b) != 0; y[r[ok], i[ok]] ^= b[ok].astype(np.int8); y[r[ok], j[ok]] ^= b[ok].astype(np.int8)
    l = psi(bits(y)).real; a = rng.random(nc) < np.exp(np.minimum(2 * (l - lc), 0)); x[a] = y[a]; lc[a] = l[a]; acc += (a & ok).mean()
t = time.time() - t; print(f"{1e3 * t / n:.1f} ms per step of {nc} chains, moved {acc / n:.3f}; {t / n * L:.1f} s per sweep", psi.stats()); con = []
for s in x[:8]:
    for i in range(L):
        for j in g.nn[i]:
            for b in (1, 2):
                if s[i] & b and not s[j] & b: q = s.copy(); q[i] ^= b; q[j] ^= b; con.append(q)
con = bits(np.array(con)); t = time.time(); psi(con); print(f"{(time.time() - t) / 8:.2f} s per sample of {len(con) / 8:.0f} connected configurations", psi.stats())
