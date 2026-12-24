import env, cell128 as c
from cell128 import *
B64 = 2 * np.pi @ np.linalg.inv((8 * fc.a).T) if False else 2 * np.pi * np.linalg.inv((8 * fc.a).T)
for n, B in [(64, B64), (128, fc.B)]:
    g, q, v = fc.modes(B)
    o = np.argsort(q)
    print(n, [(g[i].tolist(), round(float(q[i]), 3)) for i in o[:8]])
