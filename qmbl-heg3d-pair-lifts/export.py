"""Trained state -> checkpoint for state.py, with test configurations whose log|psi| comes from the C++ engine.
python export.py trained.npz params.npz instance.json configs.npz"""
import json, os, sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../research/pair-lifts-3d"))
import fn3, numpy as np, state

source, target, instance_file, configs = sys.argv[1:5]
P, x = fn3.load(source, "x")
instance = json.load(open(instance_file))
C = state.Cell(instance)
g = fn3.Gas(C.N, C.rs)
count = len(g.C.classes)
assert not np.any(P["orb"]) and not any(np.any(P[k]) for k in ("fg", "fs", "f0")) and not np.any(P["lift"][count:])
out = {k: P[k] for k in ("u", "h", "p", "ps", "fv", "ft", "flow")}
out["lift"] = P["lift"][:count]
np.savez(target, **out)
x = x[:64] * C.rs
sign, value = map(np.asarray, state.build(instance)(out, x.reshape(len(x), -1)))
o = g.ev(P, x / C.rs)
shift, flip = value - o["val"], sign * o["sign"]
print("spread of the difference in log|psi|", np.ptp(shift), "constant", shift.mean(), "signs agree up to one factor", bool(np.all(flip == flip[0])), "numbers", sum(v.size for v in out.values()))
assert np.ptp(shift) < 1e-8 and np.all(flip == flip[0])
# the overall sign of the state is a convention; the file uses that of state.py
np.savez(configs, x=x.reshape(len(x), -1), logpsi=o["val"] + 1j * np.pi * (o["sign"] * flip[0] < 0))
