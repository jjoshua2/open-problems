"""Direct sampling of the dressed state: python direct.py t w seed chains burn count thin  (t in 1e-3 per uHa/e, w in sd of E_L)"""
import sys, time, numpy as np, fn, fit
t, w = float(sys.argv[1]) * 1e-3, float(sys.argv[2]) * 177; seed, ch, burn, cnt, thin = map(int, sys.argv[3:8]); s = fn.load("nodes/params-26_30.npz"); c = time.time(); tw = [t, w, -31944.]
z = np.load(fit.B + "/bankA.npz")["x"]; start = z[np.arange(ch) % len(z), (seed + 37 * np.arange(ch)) % z.shape[1]] if seed % 2 else fn.start(ch, seed)
xs, a = fn.dvmc(s, tw, start, seed, burn, cnt, thin); c1 = time.time(); o = fn.denergy(s, tw, xs)
for i, nm in ((1, "local energy of psi'"), (2, "gradient form"), (0, "E_L of the parent, over psi'^2")): print(f"{nm:32s} %.2f +- %.2f" % fn.mean_se(o[..., i]), "sd %.0f" % o[..., i].std(), "largest dev/sd %.1f" % (np.abs(o[..., i] - np.median(o[..., i])).max() / o[..., i].std()))
print("acceptance %.3f" % a.mean(), "R-hat E %.3f log %.3f" % (fn.rhat(o[..., 1]), fn.rhat(o[..., 3])), "times %.0f %.0f" % (c1 - c, time.time() - c1)); np.savez(f"{fit.B}/direct_{sys.argv[1]}_{seed}.npz", x=xs, o=o)
