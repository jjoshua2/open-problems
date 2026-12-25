"""How much the floor moves with L: the author's L rounded to a grid, with noise, and my own L from nothing.  usage: python3 sensitivity.py NAME L.npz STEPS"""
import sys, math
import numpy as np
import refeval as r
name, file, steps = sys.argv[1], sys.argv[2], int(sys.argv[3]); c = r.read(name); p = r.Problem(c); n0 = c["mu"] * c["n0"]
L = r.load_L(file); v0 = p.floor(L); print(f"{name}: author's L {v0:.10f}  floor at n0 {v0 + n0:.8f}", flush=True)
F, e, S = r.primal(p, L); print(f"   state e^M / Z: tr K - mu n = {e:.8f}, S(c|A) = {S:.6f}, together {F:.8f}: above the floor by {F - v0:.2e}", flush=True)
for bits in (10, 13, 16): v = p.floor({q: np.rint(x * 2. ** bits) / 2. ** bits for q, x in L.items()}); print(f"   L rounded to steps of 2^-{bits}: {v:.10f}  change {v - v0:+.1e}", flush=True)
v = p.floor({q: x.astype(np.float32).astype(float) for q, x in L.items()}); print(f"   L in single precision: {v:.10f}  change {v - v0:+.1e}", flush=True)
if steps:
    v, _ = r.iterate(p, {q: np.zeros((len(x),) * 2) for q, x in p.plA.items()}, steps, save=f"/tmp/ef_ref/L/{name}_own.npz")
    print(f"{name}: my own L from L = 0, {steps} steps: {v:.10f}  floor at n0 {v + n0:.8f}, author's L {v0 + n0:.8f}", flush=True)
