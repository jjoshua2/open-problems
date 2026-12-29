"""Checkpointed direct sampling of the first-order factor. usage: screen.py out.npz t m q seed blocks [count=100] [C=64]
Each block continues the chains from the saved configurations with a fresh derived seed."""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair, cells
here = os.path.dirname(os.path.abspath(__file__))
z = np.load(os.path.join(here, "..", "host.npz"))
L, M, b, J = cells.cell(str(z["name"])); N = L * M
c = pair.Cell(N, b, J, z["f"])
out, t, m, q, seed, blocks = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
count = int(sys.argv[7]) if len(sys.argv) > 7 else 100
C = int(sys.argv[8]) if len(sys.argv) > 8 else 64
tw = pair.factor(t, m, q, 2.)
def hill(v):
    k = int(np.sqrt(len(v))); y = np.sort(np.abs(v - np.median(v)))[::-1]; return 1 / np.mean(np.log(y[:k] / y[k]))
if os.path.exists(out):
    d = np.load(out); x, E, done = d["x"], d["E"], int(d["done"])
else:
    h = C // 2
    x = np.concatenate([np.concatenate([z["x"]] * (h // len(z["x"]) + 1))[:h], c.start(h, seed)]).astype(np.int32)
    x, *_ = c.run(x, tw, seed * 1000, 400, 1, 1, 0)
    E, done = np.zeros((C, 0)), 0
t0 = time.time()
while done < blocks:
    x, o, a, xs = c.run(x, tw, seed * 1000 + done + 1, 0, count, 2, 1)
    E = np.concatenate([E, o[..., 3] / N], 1); done += 1
    np.savez(out + ".tmp.npz", x=x, E=E, done=done, tw=tw, seed=seed, xs=xs[:, ::10])
    os.replace(out + ".tmp.npz", out)
    mu, se = pair.mean_se(E); h = C // 2
    print(f"block {done} n {E.size} E/N {mu:.6f}({se:.6f}) stored {E[:h].mean():.6f} random {E[h:].mean():.6f} hill {hill(E.ravel()):.2f} acc {a.mean():.3f} {time.time()-t0:.0f}s", flush=True)
