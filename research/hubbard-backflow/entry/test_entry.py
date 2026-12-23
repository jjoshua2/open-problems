"""The packaged state (make.py) against the training engine: test_entry.py trained.npz package_dir  (chains, connected rows, isolated rows)."""
import os, sys, numpy as np; h = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.abspath(sys.argv[2]), os.path.dirname(h)]; import pbf, hubbf as H, importlib.util as iu
sp = iu.spec_from_file_location("pk", os.path.join(sys.argv[2], "host_state.py")); pk = iu.module_from_spec(sp); sp.loader.exec_module(pk); lp = pk.build(os.path.join(sys.argv[2], "state.npz"))
st, d = pbf.load(sys.argv[1]); g = st.geo; L = g.L; rng = np.random.default_rng(1); nc = 16; x = d["x"][:nc].copy(); to = lambda c: np.concatenate([(c >> 1) & 1, c & 1], 1).astype(np.int8); w = 0; bad = 0
def order(c):          # sign of ordering the electrons is a convention of the from-scratch code: compare signs up to one global factor
    return st.evaluate(c, eloc=False)[1:3]
for k in range(60):
    for z in range(nc):
        i = rng.integers(L); j = g.nn[i, rng.integers(4)]; b = 1 + rng.integers(3); m = (x[z, i] ^ x[z, j]) & b; x[z, i] ^= m; x[z, j] ^= m
    v = lp(to(x))
    if k % 6 == 0: l, s = order(x); ok = np.isfinite(l); w = max(w, abs(v.real - l)[ok].max()); bad += (np.cos(v.imag) * s < 0)[ok].sum()
print("max |d log psi|", w, "sign errors", bad)
