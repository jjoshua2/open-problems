"""Which stripe period is best? stripes.py state.npz U-independent list of t' ... : restripes one trained state (tables fixed) and measures each candidate on its smallest cell with 7/8 filling."""
import sys, numpy as np, cbf, restripe as R, hubbf as H, io, contextlib
st, _ = cbf.load(sys.argv[1]); cells = {4: 16, 6: 24, 8: 16, 12: 24}; lams = [int(q) for q in sys.argv[2].split(",")]
for t2 in map(float, sys.argv[3:]):
    out = []
    for lam in lams:
        ly = cells[lam]; nel = 6 * ly * 7 // 8
        with contextlib.redirect_stdout(io.StringIO()): s = R.make(st, 6, ly, nel, lam, t2)
        x = H.random_conf(s.geo.lat, 128, nel // 2, nel // 2, 1); r = H.seeds(128, 1); s.run(x, r, burn=60, eloc=False); _, oe, _, _ = s.run(x, r, ns=8, thin=2); e = oe / s.geo.L; out.append(f"lam {lam}: {e.mean():.4f}({e.mean(0).std(ddof=1) / 128 ** .5 * 1e4:.0f}) var {oe.var() / s.geo.L:.3f}")
    print(t2, " | ".join(out), flush=True)
