"""Repeat the sampling of the verifier's measurements at full length, with the reference C++ code.

    python full_budget_mixing.py VERIFIER all|one SEED CHAINS BURN STEPS STEP_BOHR OUT.npz     sample
    python full_budget_mixing.py VERIFIER judge OUT.json RUN.npz ...     apply the verifier's stats.diagnose

As qrec_verify/continuum.py v1.14.2: chains from uniform random positions, Gaussian Metropolis, 114 moves per sample.
The first measurement moves all electrons (burn-in 2,280 moves), the second one electron (259,920 moves). Both use
128 chains with 512 samples each and tune the step to acceptance 0.5; here it is fixed at a value that gives 0.5.
This tests mixing: it is not a verifier score.
"""
import sys

sys.path.insert(0, sys.argv[1])
from native import *

if sys.argv[2] != "judge":
    moves = sys.argv[2]
    seed, chains, burn, steps = map(int, sys.argv[3:7])
    _, p, _ = load()
    p[-2] = 1e30                              # no gradient guide: plain |psi|^2
    lib = ct.CDLL(str(REF / f"spinsector/plain_{moves}.so"))
    lib.sample.argtypes = [I, I, I, F, V, I, I, I, I, I, F, V, V, V, V]
    lib.sample.restype = None
    y = np.empty((chains, steps, 7 + N * D))
    lib.sample(D, N, N // 2, RS, p.ctypes.data, seed, chains, burn, steps, N, float(sys.argv[7]) / RS, None, y.ctypes.data, None, None)
    print("acceptance", y[:, -1, 6].mean())
    np.savez(sys.argv[8], logabs=y[:, :, 0], E=y[:, :, 5] * N * 1e-6)
else:
    from qrec_verify import stats
    Z = [np.load(f) for f in sys.argv[4:]]
    E, G = (np.concatenate([z[k] for z in Z]) for k in ("E", "logabs"))
    card = {}
    for k in sorted({64, 128, 256, E.shape[1]}):
        if k <= E.shape[1]:
            d = stats.diagnose(E[:, :k], G[:, :k], per_site_divisor=float(N)).to_dict()
            card[f"{len(E)} chains, {k} samples per chain"] = d
            print(k, "samples per chain", round(d["mean"] / N * 1e6, 2) if "mean" in d else "", *[f"\n   {g['name']}: {g['status']}, {g['detail']}" for g in d["gates"]])
    Path(sys.argv[3]).write_text(json.dumps(card, indent=1, default=float) + "\n")
