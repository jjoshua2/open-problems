import sys, time, numpy as np, cell576
bc = sys.argv[1]; C = int(sys.argv[2]); seed = int(sys.argv[3])
t0 = time.time()
x = cell576.start(C, seed)
for k, (T, b) in enumerate(zip((2., 1., .4, .1, 1e-3), (15, 10, 10, 10, 20))):
    c = cell576.load(bc, T)
    x, o, a, _ = c.run(x, cell576.pair.HOST, seed * 10 + k, b, 2, 1, 0, mode=0)
    print(bc, seed, T, "E/N", (o[:, -1, 0] / c.N).round(4), a.mean().round(3), flush=True)
c = cell576.load(bc)
np.save(f"start_{bc}_s{seed}.npy", x)
x2, o, a, xs = c.run(x, cell576.pair.HOST, 5 + seed, 6, 10, 2, 0, mode=0)
m, s = cell576.pair.mean_se(o[..., 0] / c.N)
print(bc, "seed", seed, "Dirac", m, s, "acc", a.mean(), "time", time.time() - t0, flush=True)
np.save(f"start_{bc}_s{seed}.npy", x2)
