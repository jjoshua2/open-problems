"""The 24-site open Hubbard chain with 10 + 10 electrons as two tiles of 12 sites with 5 + 5: the exact ground state of each tile."""
import json, os, numpy as np
from pyscf import fci
inst = json.load(open(os.path.expanduser("instances/Hubbard/chain_24_O_10_8.json"))); print(inst["params"], [(r["energy"], r["method"]) for r in inst["rows"]])
m, U, t = 12, inst["params"]["U"], inst["params"].get("t", 1)
h = -t * (np.eye(m, k=1) + np.eye(m, k=-1)); g = np.zeros((m,) * 4); g[(np.arange(m),) * 4] = U
s = fci.direct_spin1.FCI(); s.conv_tol, s.max_cycle = 1e-12, 500
e, c = s.kernel(h, g, m, (5, 5)); print("energy", 2 * e, "per site", 2 * e / 24)
np.savez("hub.npz", c=c, shape=np.array([m, 5, 5])); json.dump(dict(energy=2 * e, per_site=e / 12), open("hub.json", "w"))
