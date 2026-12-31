"""Large sample bank with local energy and node gradients: python bank.py seed chains count thin out"""
import os, sys, time, numpy as np, fn
B = os.environ.get("BANKS", "/home/user/banks"); seed, ch, cnt, thin = map(int, sys.argv[1:5]); s = fn.load("nodes/params-26_30.npz"); t = time.time()
xs, o, a = s.vmc(fn.start(ch, seed), seed, 4000, cnt, thin, .13)
print("E", fn.mean_se(o[:, :, 4]), "Rhat log", fn.rhat(o[:, :, 0]), "acc", a.mean(), "time", time.time() - t)
_, _, g = s.parts(xs); np.savez(f"{B}/{sys.argv[5]}.npz", x=xs.astype(np.float32), e=o[:, :, 4].astype(np.float32), g=g.reshape(xs.shape).astype(np.float32))
