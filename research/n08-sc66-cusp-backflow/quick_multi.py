# quick paired comparison of several states on a subsample of stored blocks.
# usage: quick_multi.py rs nsub drop states(comma, e.g. base,proj,refit_step3)
from energy import *
import sys, glob, time
rs = int(sys.argv[1]); nsub = int(sys.argv[2]); drop = int(sys.argv[3]); states = sys.argv[4].split(",")
apply, p, L = load_state(rs)
ev = make_eval(apply, rs, L, chunk=int(os.environ.get("CHUNK", 16)))
P = {s: {k: np.asarray(v) for k, v in np.load(f"params/rs{rs}_{s}.npz").items()} for s in states}
os.makedirs("quick", exist_ok=True)
tag = "-".join(states)
for d in sorted(glob.glob(f"runs/rs{rs}_*")):
    run = os.path.basename(d)
    fs = [f for f in sorted(glob.glob(d + "/block*.npz")) if int(f[-8:-4]) >= drop]
    if not fs: continue
    Xs = np.concatenate([np.load(f)["X"].reshape(-1, 198) for f in fs])
    idx = np.linspace(0, len(Xs) - 1, min(nsub, len(Xs))).astype(int)
    X = Xs[idx]
    of = f"quick/multi_{run}_d{drop}_n{len(X)}_{tag}.npz"
    if os.path.exists(of): continue
    t = time.time(); res = dict(X=X, idx=idx, nblocks=len(fs), nblocks_first=int(fs[0][-8:-4]))
    for s in states:
        o = ev(P[s], X)
        for q in ("E", "T_lap", "T_grad", "lp"):
            res[f"{q}_{s}"] = o[q]
    np.savez(of + ".tmp.npz", **res); os.replace(of + ".tmp.npz", of)
    msg = " ".join(f"{s}-base {(res[f'E_{s}'] - res['E_base']).mean() / N * 1e6:+.1f}+-{(res[f'E_{s}'] - res['E_base']).std(ddof=1) / np.sqrt(len(X)) / N * 1e6:.1f}" for s in states if s != "base")
    print(run, "blocks", len(fs), "n", len(X), "Ebase/e", res["E_base"].mean() / N, msg, "secs", round(time.time() - t), flush=True)
