"""Independent VMC of a smooth dress-3d state (no factor).
python evaluate.py state.npz N rs tau seed chains draws [start]   start: uniform (default) | crowd:<scale> | walkers
Energies in microhartree per electron. Prints energy, split R-hat, kinetic balance K<lap + 2 |grad|^2> (should be 0),
and the two kinetic estimators."""
import json, os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D3 = os.path.join(HERE, "..", "dress-3d"); sys.path.insert(0, D3); os.chdir(D3)
import fn3
from vmc3 import mean_se, rhat
path, N, rs, tau, seed, chains, draws = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
start = sys.argv[8] if len(sys.argv) > 8 else "uniform"
path = path if os.path.isabs(path) else os.path.join(HERE, path)
g = fn3.Gas(N, rs); z = np.load(path); P = {k: z[k] for k in fn3.KEYS}
rng = np.random.default_rng(seed)
if start == "walkers" and "x" in z.files and len(z["x"]) >= chains: x = z["x"][:chains]
elif start.startswith("crowd"):
    s = float(start.split(":")[1]) if ":" in start else 0.3
    c = rng.random((chains, 1, 3)) * g.C.L; x = (c + s * g.C.L * (rng.random((chains, N, 3)) - .5)) % g.C.L
else: x = rng.random((chains, N, 3)) * g.C.L
burn = int(os.environ.get("BURN", 40))
xs, a = g.sample(P, x, seed, burn, draws, int(os.environ.get("THIN", 10)), tau); o = g.ev(P, xs)
e = o["E"]; bal = g.K * (o["lap"] + 2 * o["g2"])
half = lambda q: [float(q[:, : q.shape[1] // 2].mean()), float(q[:, q.shape[1] // 2 :].mean())]
out = dict(state=os.path.basename(path), N=N, rs=rs, seed=seed, start=start, samples=int(e.size), energy=mean_se(e), sd=float(e.std()),
           rhat=[rhat(e), rhat(o["val"])], balance=mean_se(bal), T_lap=mean_se(-g.K * o["lap"]), T_grad=mean_se(g.K * o["g2"]),
           halves=half(e), acceptance=float(a[0]))
print(json.dumps(out)); 
if len(sys.argv) > 9: json.dump(out, open(sys.argv[9] if os.path.isabs(sys.argv[9]) else os.path.join(HERE, sys.argv[9]), "w"), indent=1)
