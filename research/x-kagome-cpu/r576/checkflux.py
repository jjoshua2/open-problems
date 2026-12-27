import numpy as np, dirac
from geom import *
keys, idx, pos, sites = build()
B = bonds(keys, idx, pos)
adj = dirac.adjacency(len(pos), B)
tri = dirac.cycles(adj, len(pos), 3)
hx = dirac.cycles(adj, len(pos), 6)
for bc in [(0,0),(0,1),(1,0),(1,1)]:
    z = np.load(f"mf_{bc[0]}{bc[1]}.npz")
    sg = z["sign"]
    tp = [int(np.prod([sg[b] for b in bs])) for bs, w in tri.values()]
    hp = [int(np.prod([sg[b] for b in bs])) for bs, w in hx.values()]
    lp = []
    d = dirac.mean_field(*bc)
    for bs in d["loops"]:
        lp.append(int(np.prod([sg[b] for b in bs])))
    print(bc, "tri products", set(tp), "hex products", set(hp), "loop products", lp, "loops", [len(l) for l in d["loops"]])
