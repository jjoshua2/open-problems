"""budget.py DIR CODE PARAMS CONFIGS SITES HOURS: samples (a multiple of 4096) that a Hubbard state can finish in HOURS on this machine, from the time of one log psi call.
A run of the verifier that stops at its time limit does not qualify, so the budget has to fit."""
import importlib.util, os, sys, time
import numpy as np
d, code, par, cfg, L, hours = sys.argv[1:7]; L = int(L); os.chdir(d)
s = importlib.util.spec_from_file_location('state', code); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); f = m.build(par)
c = np.load(cfg); x = next(c[k] for k in c.files if c[k].ndim == 2 and c[k].shape[1] == 2 * L); x = np.tile(x, (2048 // len(x) + 1, 1))[:2048]
f(x[:64]); t = time.time(); f(x); a = (time.time() - t) / 2048; t = time.time(); [f(x[:64]) for _ in range(16)]; b = (time.time() - t) / 1024      # large batches (local energies), small ones (moves)
per = L * b + 2.4 * L * a; burn = 256 * 128 * L * b      # time of a sample (moves and local energy) and of the burn-in (128 chains)
n = int((float(hours) * 3600 - burn) / per) // 4096 * 4096
print(f'{a * 1e3:.3f} and {b * 1e3:.3f} ms a call in large and small batches, room for {n} samples', file=sys.stderr); print(max(4096, min(131072, n)))
