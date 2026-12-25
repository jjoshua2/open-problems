"""Size bounds of means on random real even states of 6 sites (dense matrices): |<s>| <= size(s, p) with p = largest <n_i>.
Also the bound on <n> itself (`share`) on tori whose lowest state is known: 4x4 and 4x6 (floor of e(h') from the 4x4 torus where allowed)."""
import itertools, json
import numpy as np
import ed

rng = np.random.default_rng(11)
l, r = np.array([[0.], [1]]), np.array([[1.], [0]])
letter = {"1": np.eye(2), "+": l @ r.T, "-": r @ l.T, "n": l @ l.T}
n = 6
count = np.array([bin(i).count("1") for i in range(2**n)])
bits = np.array([[i >> (n - 1 - j) & 1 for j in range(n)] for i in range(2**n)])
tight, bad, total = {}, 0, 0
words = ["".join(w) for k in range(1, 5) for w in itertools.product("n+-", repeat=k) if (k - w.count("n")) % 2 == 0]
ops = {}
for w in words:
    M = np.eye(1)
    for c in w + "1" * (n - len(w)): M = np.kron(M, letter[c])
    ops[w] = M
for trial in range(400):
    v = rng.normal(size=2**n) * np.exp(-rng.uniform(0, 2.5) * count) * (count % 2 == 0)
    if trial % 4 == 0:                       # few configurations: extreme cases
        v *= rng.random(2**n) < .1
        v[0] += .3
    v /= np.linalg.norm(v)
    p = (bits * (v**2)[:, None]).sum(0).max()
    for w, M in ops.items():
        m = abs(v @ M @ v)
        kind = ("flip and n" if "n" in w and ("+" in w or "-" in w) else "n only" if "+" not in w and "-" not in w else "both + and -" if "+" in w and "-" in w else "only + or only -")
        size = {"flip and n": p / 2, "n only": p, "both + and -": min(p, .5), "only + or only -": min(p**.5, .5)}[kind]
        total += 1; bad += m > size + 1e-12
        if size > 0: tight[kind] = max(tight.get(kind, 0), m / size)
print("means", total, "above the bound", bad, " largest ratio", {k: round(v, 3) for k, v in tight.items()})

small = [json.loads(x) for x in open("/tmp/ising_ref/mine/ed24.json")]
torus = {float(q["h"]): q["floor"] / 16 for q in small if q["ringW"] and q["ringP"] and q["W"] == q["P"] == 4}
cell = {float(q["h"]): q["rayleigh"] / 16 for q in small if not q["ringW"] and not q["ringP"] and q["W"] == q["P"] == 4}
for h in (2.5, 3.0, 3.05):
    out, x = ed.ground(4, 4, 1, 1, h, floor=False)
    F = np.empty(len(x)); ed.lib.flipsum(x.ctypes.data_as(ed.ctypes.c_void_p), F.ctypes.data_as(ed.ctypes.c_void_p), 15, 1)
    true = (1 - (x @ F) / 16) / 2
    bound = min((1 - (torus[f] - cell[h]) / (h - f)) / 2 for f in torus if f < h - .04)
    print(f"h {h}: <n> in the 4x4 torus {true:.5f} (exact)  <=  bound {bound:.5f} (the same two energies as in the certificate)")
