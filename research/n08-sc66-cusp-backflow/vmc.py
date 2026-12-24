# Metropolis VMC for the sc_66 SJB states, checkpointed per block.
# usage: vmc.py rs tag paramsfile start(uniform|compressed) seed nchains sweeps_per_block nblocks
from common import *
import sys, time, pickle
rs = int(sys.argv[1]); tag = sys.argv[2]; pf = sys.argv[3]; start = sys.argv[4]
seed = int(sys.argv[5]); nch = int(sys.argv[6]); spb = int(sys.argv[7]); nblocks = int(sys.argv[8])
apply, p0, L = load_state(rs)
params = {k: np.asarray(v) for k, v in np.load(pf).items()}
lp_fn = jax.jit(apply)
outdir = f"runs/rs{rs}_{tag}_{start}"
os.makedirs(outdir, exist_ok=True)
ck = os.path.join(outdir, "ckpt.pkl")

def logp(X):
    return 2.0 * np.asarray(lp_fn(params, X)[1])

def init_X(rng):
    if start == "uniform":
        return rng.uniform(0, L, (nch, 3 * N))
    # compressed: uniform in the central cube of side 0.5 L (volume fraction 0.125)
    return L / 2 + 0.5 * L * (rng.uniform(0, 1, (nch, 3 * N)) - 0.5)

step = 0.5 * rs   # single-electron gaussian std; tuned in equilibration
if os.path.exists(ck):
    st = pickle.load(open(ck, "rb"))
else:
    rng = np.random.default_rng(seed)
    X = init_X(rng)
    st = dict(rng=rng.bit_generator.state, X=X, lp=logp(X), block=0, step=step, acc=[], warm=0)
    pickle.dump(st, open(ck, "wb"))

def sweep(st):
    rng = np.random.default_rng(); rng.bit_generator.state = st["rng"]
    X = st["X"]; lp = st["lp"]; nacc = 0; ntr = 0
    for e in range(N):
        prop = X.copy()
        prop[:, 3 * e:3 * e + 3] = (prop[:, 3 * e:3 * e + 3] + rng.normal(0, st["step"], (nch, 3))) % L
        lpn = logp(prop)
        u = np.log(rng.uniform(size=nch))
        acc = u < lpn - lp
        X[acc] = prop[acc]; lp[acc] = lpn[acc]
        nacc += acc.sum(); ntr += nch
    st["rng"] = rng.bit_generator.state; st["X"] = X; st["lp"] = lp
    return nacc / ntr

# warm-up: until st["warm"] reaches the target, adapt step
WARM = int(os.environ.get("WARM", 60))
while st["warm"] < WARM:
    a = sweep(st); st["warm"] += 1
    if st["warm"] % 10 == 0:
        if a < 0.3: st["step"] *= 0.8
        elif a > 0.6: st["step"] *= 1.25
    if st["warm"] % 10 == 0:
        pickle.dump(st, open(ck + ".tmp", "wb")); os.replace(ck + ".tmp", ck)
        print("warm", st["warm"], "acc", round(a, 3), "step", round(st["step"], 4), "lp", round(float(np.mean(st["lp"]) / 2), 2), flush=True)

while st["block"] < nblocks:
    b = st["block"]
    Xs = []; lps = []; accs = []
    for s in range(spb):
        accs.append(sweep(st))
        Xs.append(st["X"].copy()); lps.append(st["lp"].copy())
    np.savez(os.path.join(outdir, f"block{b:04d}.npz"), X=np.array(Xs), lp=np.array(lps) / 2, acc=np.mean(accs))
    st["block"] = b + 1
    pickle.dump(st, open(ck + ".tmp", "wb")); os.replace(ck + ".tmp", ck)
    print("block", b, "acc", round(float(np.mean(accs)), 3), "lp", round(float(np.mean(lps) / 2), 2), time.strftime("%H:%M:%S"), flush=True)
print("done", flush=True)
