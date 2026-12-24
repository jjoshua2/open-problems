# Evaluate extra states on the configurations already scored in quick/multi_*_base-proj.npz (reuses saved base/proj values).
# usage: eval_extra.py rs extra_states(comma) [run_glob]
from energy import *
import sys, glob, time
rs = int(sys.argv[1]); extra = sys.argv[2].split(","); pat = sys.argv[3] if len(sys.argv) > 3 else f"quick/multi_rs{rs}_*_base-proj.npz"
apply, p, L = load_state(rs)
ev = make_eval(apply, rs, L, chunk=int(os.environ.get("CHUNK", 2)))
P = {s: {k: np.asarray(v) for k, v in np.load(f"params/rs{rs}_{s}.npz").items()} for s in extra}
tag = "base-proj-" + "-".join(extra)
for f in sorted(glob.glob(pat)):
    run = os.path.basename(f)[len("multi_"):].split("_d")[0]
    of = f"quick/multi_{run}_d2_n{len(np.load(f)['X'])}_{tag}.npz"
    if os.path.exists(of): continue
    res = dict(np.load(f)); X = res["X"]; t = time.time()
    for s in extra:
        o = ev(P[s], X)
        for q in ("E", "T_lap", "T_grad", "lp"):
            res[f"{q}_{s}"] = o[q]
    np.savez(of + ".tmp.npz", **res); os.replace(of + ".tmp.npz", of)
    msg = " ".join(f"{s}-base {(res[f'E_{s}'] - res['E_base']).mean() / N * 1e6:+.1f}+-{(res[f'E_{s}'] - res['E_base']).std(ddof=1) / np.sqrt(len(X)) / N * 1e6:.1f}" for s in extra)
    print(run, "n", len(X), msg, "secs", round(time.time() - t), flush=True)
