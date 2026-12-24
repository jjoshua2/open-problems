"""cbf_host against the engine: random and equilibrated configurations, Markov chains answered row by row, connected configurations. test_host.py state.npz"""
import os, sys, numpy as np
H0 = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(H0, "..", ".."), H0]; import cbf, ppf, hubbf as H, cbf_host_state
f = sys.argv[1]; PAIRED = "F" in np.load(f).files; TOL = 1e-3 if PAIRED else 1e-6      # updates of the Pfaffian lose digits near its zeros
st, _ = (ppf if PAIRED else cbf).load(f); g = st.geo; L = g.L; psi = cbf_host_state.build(f); bits = lambda x: np.concatenate([x >> 1, x & 1], 1).astype(np.int8); rng = np.random.default_rng(1)
def ref(x): _, l, s, _, _ = st.evaluate(x, eloc=False); return l + 1j * np.pi * (s < 0)
def check(name, a, b): d = np.abs(np.exp(1j * (a.imag - b.imag)) * np.exp(np.minimum(a.real - b.real, 50)) - 1).max(); print(f"{name}: largest relative difference of psi {d:.1e}", "ok" if d < TOL else "FAILED"); return d < TOL
nc = 8; x = H.random_conf(g.lat, nc, st.N // 2, st.N // 2, 5); st.run(x, H.seeds(nc, 5), burn=10, eloc=False); ok = check("from scratch", psi(bits(x)), ref(x))
def move(s, any_two=False):                                 # one electron hops, or two sites exchange their states
    s = s.copy()
    while True:
        i = rng.integers(L); j = rng.integers(L) if any_two else g.nn[i, rng.integers(4)]
        if any_two and s[i] != s[j]: s[i], s[j] = s[j], s[i]; return s
        b = 1 + rng.integers(2)
        if not any_two and (s[i] ^ s[j]) & b: s[i] ^= b; s[j] ^= b; return s
cur, lc, asked, got = x.copy(), psi(bits(x)), [], []
for t in range(240):                                        # Metropolis chains that see only the host's answers
    y = np.stack([move(s, t % 4 == 0) for s in cur]); l = psi(bits(y)); asked.append(y); got.append(l); a = rng.random(nc) < np.exp(np.minimum(2 * (l - lc).real, 0)); cur[a] = y[a]; lc[a] = l[a]
ok &= check("chains", np.concatenate(got), ref(np.concatenate(asked))); print("full, steps, near", psi.stats())
con = np.concatenate([np.stack([cur[k]] + [move(cur[k]) for _ in range(150)]) for k in range(4)]); ok &= check("connected", psi(bits(con)), ref(con)); print("full, steps, near", psi.stats()); sys.exit(not ok)
