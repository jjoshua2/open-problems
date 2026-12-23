"""Random directions must agree with all coordinates on average, and both kinetic estimators with each other."""
import numpy as np, fn, dress
s = fn.load("nodes/params-26_30.npz"); z = np.load("/home/user/banks/bankA.npz")["x"][::4, ::200].reshape(-1, 52).astype(float); o, _ = s.ev(z); tw = dress.settings(o, 2, 1e-3)
e, a, d = fn.clocks(s, tw + [0, 0], z); q = [np.einsum("ski,sli->kl", r, r) / len(z) for r in [d] + [fn.clocks(s, tw + [0, 0], z, nd=k)[2] for k in (8, 26)]]; print("A matrix full / 8 dirs / 26 dirs\n", np.round(np.stack(q).reshape(3, -1)))
o1 = fn.denergy(s, tw + [6e-4, 1.3e-3], z, 1e-3); o2 = fn.denergy(s, tw + [6e-4, 1.3e-3], z, 5e-4); print("step halved: largest change of the local energy", np.abs(o1[:, 1] - o2[:, 1]).max(), "median", np.median(np.abs(o1[:, 1] - o2[:, 1])), "gradient form", np.abs(o1[:, 2] - o2[:, 2]).max())
