"""Energy of trained states on their own samples: paircheck.py chains sweeps state.npz... (paired files are recognised by their pair function)"""
import os, sys, time, numpy as np, cbf, ppf, hubbf as H
nc, ns = map(int, sys.argv[1:3]); SEED = int(os.environ.get("SEED", 4242))
for path in sys.argv[3:]:
    d = dict(np.load(path)); st = (ppf if "F" in d else cbf).load(path)[0]; L = st.geo.L; k = 1 if "F" in d else 4; x = np.tile(d["x"], (nc // len(d["x"]) + 1, 1))[:nc].astype(np.int8).copy(); t = time.time(); _, oe, _, info = st.run(x, H.seeds(nc, SEED), burn=30, ns=k * ns, thin=2, every=8)
    m = oe.mean(0) / L; print(f"{path} E {m.mean():.5f} +- {m.std(ddof=1) / nc ** .5:.5f} var/L {oe.var() / L:.4f} samples {oe.size} drift {info[1]:.0e} [{time.time() - t:.0f}s]", flush=True)
