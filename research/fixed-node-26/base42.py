"""42 electrons, rs 30: patunz's published 36 parameters (checkpoint sha256 a8dbe799...), alone or with the 26-electron three-electron field carried over unchanged in units of rs."""
import os, numpy as np, fn
W = os.environ.get("W42", "/home/user/w42/HEG2D-hierarchy_models.npz")
def state(field=False):
    z = np.load(W); base = np.concatenate([z["u_par"], z["u_anti"], z["eta_par"], z["eta_anti"], z["p"]]); f = np.zeros(41); node = np.zeros(17)
    if field: p = np.load(fn.PARENT + "/nodes/params-26_30.npz"); f[:32] = p["field"][:32]; f[32:40] = p["field"][32:40] * 26 / 42; f[40] = p["field"][40]; node = p["node"]
    return fn.State(30, base, f, node, 1)
if __name__ == "__main__":
    import sys, time; s = state(int(sys.argv[1])); t = time.time(); xs, o, a = s.vmc(fn.start(64, 5), 5, 2500, 60, 25, .10); print("E %.1f +- %.1f" % fn.mean_se(o[:, :, 4]), "sd", o[:, :, 4].std(), "acc", a.mean(), "R-hat", fn.rhat(o[:, :, 4]), fn.rhat(o[:, :, 0]), "time", time.time() - t); np.savez(f"/home/user/banks/b42_{sys.argv[1]}.npz", x=xs, e=o[:, :, 4])
