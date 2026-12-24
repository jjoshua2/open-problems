"""Energy of the paired states at larger fields, each sampled from its own distribution.
pairrun.py state.npz chains sweeps channel field,field,... Field 0 is the determinant state run through the same code. The tables are those of the trained state, so a rise can be partly their mismatch."""
import sys, time, numpy as np, cbf, ppf, pairscan, hubbf as H
if __name__ == "__main__":
    st, D = cbf.load(sys.argv[1]); nc, ns = map(int, sys.argv[2:4]); S = pairscan.channels(st.geo)[sys.argv[4]]; h, a, e = pairscan.onebody(st); L = st.geo.L; x = np.tile(D["x"], (nc // len(D["x"]) + 1, 1))[:nc].astype(np.int8).copy(); rng = H.seeds(nc, 79)
    for f in map(float, sys.argv[5].split(",")):
        t = time.time(); F, inf = (ppf.slater(st.Phi), dict(gap=e.min() - a.max())) if f == 0 else ppf.pairfunction(h, f * S, st.N); y = x.copy(); _, oe, _, info = ppf.State(st, F).run(y, rng, burn=60, ns=ns, thin=2); m = oe.mean(0) / L
        print(f"{sys.argv[1]} {sys.argv[4]} field {f:4.2f}: E {m.mean():+.5f} +- {m.std(ddof=1)/nc**.5:.5f}, first half {oe[:ns//2].mean()/L:+.5f}, var/L {oe.var()/L:.4f}, gap {inf['gap']:.3f}, acc {info[0]:.3f} drift {info[1]:.0e} [{time.time()-t:.0f}s]", flush=True)
