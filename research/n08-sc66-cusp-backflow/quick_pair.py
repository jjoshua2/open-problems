# quick paired comparison on a subsample of stored blocks: usage quick_pair.py rs nsub drop
from energy import *
import sys, glob, time
rs = int(sys.argv[1]); nsub = int(sys.argv[2]); drop = int(sys.argv[3])
apply, p, L = load_state(rs)
ev = make_eval(apply, rs, L)
base = {k: np.asarray(v) for k, v in np.load(f"params/rs{rs}_base.npz").items()}
proj = {k: np.asarray(v) for k, v in np.load(f"params/rs{rs}_proj.npz").items()}
os.makedirs("quick", exist_ok=True)
for d in sorted(glob.glob(f"runs/rs{rs}_*")):
    run = os.path.basename(d)
    fs = [f for f in sorted(glob.glob(d + "/block*.npz")) if int(f[-8:-4]) >= drop]
    if not fs: continue
    Xs = np.concatenate([np.load(f)["X"].reshape(-1, 198) for f in fs])
    idx = np.linspace(0, len(Xs) - 1, min(nsub, len(Xs))).astype(int)
    X = Xs[idx]
    of = f"quick/{run}_d{drop}_n{len(X)}.npz"
    if os.path.exists(of): continue
    t = time.time()
    ob = ev(base, X); op = ev(proj, X)
    np.savez(of, X=X, **{f"{q}_base": ob[q] for q in ("E", "T_lap", "T_grad", "lp")}, **{f"{q}_proj": op[q] for q in ("E", "T_lap", "T_grad", "lp")}, nblocks=len(fs))
    dd = (op["E"] - ob["E"]) / N * 1e6
    print(run, "blocks", len(fs), "n", len(X), "Ebase/e", ob["E"].mean() / N, "proj-base uHa/e", dd.mean(), "+-", dd.std(ddof=1) / np.sqrt(len(dd)), "secs", round(time.time() - t), flush=True)
