# Evaluate stored VMC blocks: local energies of baseline, projection, refit on the samples of each run.
# usage: evaluate.py rs   (checkpointed per block in eval/rs{rs}/...)
from energy import *
import sys, glob, time
rs = int(sys.argv[1])
apply, p, L = load_state(rs)
ev = make_eval(apply, rs, L)
states = {"base": f"params/rs{rs}_base.npz", "proj": f"params/rs{rs}_proj.npz"}
for f in sorted(glob.glob(f"params/rs{rs}_refit_step*.npz")):
    states[os.path.basename(f)[len(f"params/rs{rs}_"):-4]] = f
P = {k: {kk: np.asarray(v) for kk, v in np.load(f).items()} for k, f in states.items()}
os.makedirs(f"eval/rs{rs}", exist_ok=True)
only = sys.argv[2].split(",") if len(sys.argv) > 2 else None
for d in sorted(glob.glob(f"runs/rs{rs}_*")):
    run = os.path.basename(d)
    if only and run not in only:
        continue
    for bf in sorted(glob.glob(d + "/block*.npz")):
        b = os.path.basename(bf)[:-4]
        of = f"eval/rs{rs}/{run}_{b}.npz"
        have = dict(np.load(of)) if os.path.exists(of) else {}
        todo = [k for k in P if f"E_{k}" not in have]
        if not todo:
            continue
        z = np.load(bf)
        X = z["X"].reshape(-1, 198)          # (sweeps, chains, ...) -> flat, order sweep-major
        res = dict(have); res["X"] = X
        for k in todo:
            o = ev(P[k], X)
            for q in ("E", "T_lap", "T_grad", "V", "lp"):
                res[f"{q}_{k}"] = o[q]
        np.savez(of + ".tmp.npz", **res); os.replace(of + ".tmp.npz", of)
        print(run, b, "done", todo, time.strftime("%H:%M:%S"), flush=True)
print("all done", flush=True)
