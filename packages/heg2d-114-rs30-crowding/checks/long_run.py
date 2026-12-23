"""One independent long run of the packaged state: python long_run.py SEED OUT.npy"""
import sys, time
from native import *
seed, out = int(sys.argv[1]), sys.argv[2]
lib, p, c = load()
t = time.time()
y = draw(lib, p, seed, 32, 1600, 3000, 6)
np.save(out, y)
print(seed, "seconds", round(time.time() - t), "acceptance", y[:, -1, 6].mean(), flush=True)
