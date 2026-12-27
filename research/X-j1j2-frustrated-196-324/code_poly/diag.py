import sys, numpy as np, math
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify.stats import tails
for fn in sys.argv[1:]:
    o = np.load(fn); e = o[..., 4]
    t = tails(e)
    cm = e.mean(1)
    # frozen chains: chain whose samples never change? use variance zero or acceptance not stored; check identical consecutive
    frozen = int((e.std(1) == 0).sum())
    z = (cm - cm.mean()) / (cm.std(ddof=1) / 1)
    print(fn, "E %.6f" % e.mean(), "Hill %.2f (sqrt-n %.2f, 0.1%% %.2f)" % (t["alpha"], t["alpha_sqrt_n"], t["alpha_0p1pct"]), "trim shift %.2f" % t["trim_1e-4_shift_iid_sigma"], "frozen", frozen, "chain mean spread %.5f" % cm.std(ddof=1), "worst chain z %.1f" % np.abs(z).max(), "n", e.size)
