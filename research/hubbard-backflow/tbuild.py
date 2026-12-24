"""replaying a run's shared steps on its own cell must give the trained state; a carried state must keep the symmetry"""
import sys, numpy as np, joint as J, hubbf as H
r = J.Ref(); d = np.load(sys.argv[1]); z = tuple(map(int, str(d["cells"]).split(";")[0].split(",")[:3])); c = J.Cell(r, *z); n = len(d["hist"]); a = J.build(c, sys.argv[1], 1 / n); b = c.state(d["th"], d["Phi0"]); x = d["x0"][:16].copy(); la, lb = a.evaluate(x)[:2][::1], b.evaluate(x)[:2]
print("replay: energy", abs(la[0] - lb[0]).max(), "log psi up to a constant", np.ptp(la[1] - lb[1])); av = J.build(c, sys.argv[1]); print("average: energy", av.evaluate(x)[0].mean() / c.L, lb[0].mean() / c.L)
P = np.concatenate([d["x0"]]); print("density of doubled or empty sites", ((P == 0) | (P == 3)).mean(), "pair factors, far end minus near", np.round(d["th"][r.sl("J")].reshape(3, J.JX, J.JY)[:, :4, :9], 3).tolist())
