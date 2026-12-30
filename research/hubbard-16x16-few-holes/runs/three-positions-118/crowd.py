"""crowded starts for the summed state, 16 chains each: exact arrangements in the package (must be finite or zero), then chains after 40 random hops. crowd.py"""
import sys, time, ctypes, numpy as np
sys.argv = ["x", "/tmp/none", "1", "16", "0", "0", "parent"]; src = open("/home/claude/sh/symrun.py").read().split("if os.path.exists(out)")[0]; exec(src)
N = st.N[0]; rng = np.random.default_rng(5); X_, Y_ = g.lat.x, g.lat.y; o0 = np.argsort(Y_ * g.lx + X_)
def doublons(): s = np.zeros(L, np.int8); s[np.roll(o0, rng.integers(L))[:N]] = 3; return s
def clump(): s = np.zeros(L, np.int8); q = np.roll(o0, rng.integers(g.ly) * g.lx)[:2 * N]; s[q] = np.where((X_[q] + Y_[q]) % 2 == 0, 1, 2); return s
def ferro(): s = np.zeros(L, np.int8); q = np.roll(o0, rng.integers(g.ly) * g.lx)[:2 * N]; s[q[:N]] = 1; s[q[N:]] = 2; return s
def chess(): s = np.zeros(L, np.int8); e = np.flatnonzero((X_ + Y_) % 2 == 0); s[rng.permutation(e)[:N]] = 3; return s
def shake(X, n=40):
    for c_ in X:
        k = 0
        while k < n: i, t = rng.integers(L), rng.integers(2); j = g.nn[i, rng.integers(4)]; ok = (c_[i] >> t & 1) and not (c_[j] >> t & 1); k += ok; c_[i] ^= ok << t; c_[j] ^= ok << t
    return X
import importlib.util; sp = importlib.util.spec_from_file_location("hs", "/home/claude/pk/pkg/118s/host_state.py"); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); host = m.build("/home/claude/pk/pkg/118s/state.npz")
for nm, f in dict(doublon_block=doublons, holes_together=clump, spins_apart=ferro, one_sublattice=chess).items():
    X = np.stack([f() for _ in range(16)]); z = host(np.concatenate([X & 1, X >> 1], 1).astype(np.int8)); x = shake(X).astype(np.int8); z1 = host(np.concatenate([x & 1, x >> 1], 1).astype(np.int8)); r = H.seeds(16, 77); mx = [z1.real.mean().round(1)]; dr = 0
    for b in (20, 80, 100): _, l, _, i = srun(x, r, burn=b - 1, ns=1, thin=1, eloc=False); mx.append((l.mean().round(1), l.max().round(1))); dr = max(dr, i[1])
    chk = np.ptp(host(np.concatenate([x & 1, x >> 1], 1).astype(np.int8)).real - l[0]); e, l, _, _ = srun(x, r, ns=10, thin=2); q = e.mean(0) / L
    print(f"{nm:16s} exact: {np.isfinite(z.real).sum()} finite, max {z.real.max():.1f}; after hops and 0/20/100/200 sweeps {[tuple(map(float, np.atleast_1d(v))) for v in mx]} E {q.mean():.5f}({q.std(ddof=1)/4:.5f}) worst {q.max():.4f} log|psi| {l.mean():.1f} host-sampler {chk:.0e} drift {dr:.0e}", flush=True)
