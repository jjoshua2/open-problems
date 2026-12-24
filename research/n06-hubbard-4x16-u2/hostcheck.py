import numpy as np, sys
import host, sampler as S, jastrow as J
from hub import bonds, adjacency
nf = int(sys.argv[1]); ns = int(sys.argv[2])
A, N = host.pad_adj(adjacency(64, bonds(4, 16)))
d = np.load(f"orb_uhf_{nf}.npz"); Mu, Md = d["Mu"], d["Md"]
C, nc = J.classes(); g, Vc, Vs = J.mats(np.load(f"jastrow_uhf_{nf}.npz")["theta"], C, nc)
rng = np.random.default_rng(5 + nf)
E = []; 
for c in range(8):
    up = np.uint64(sum(1 << int(s) for s in rng.permutation(64)[:nf])); dn = np.uint64(sum(1 << int(s) for s in rng.permutation(64)[:nf]))
    ou, od, oe, acc, up, dn = S.mc(up, dn, Mu, Md, A, N, 2.0, g, Vc, Vs, 300, ns // 8, 4, 900 + 31 * c + nf, 0.2)
    E.append(oe)
E = np.array(E); cm = E.mean(1)
print(nf, "host energy %.4f +- %.4f (8 chains x %d), chain means" % (E.mean(), cm.std(ddof=1) / np.sqrt(8), ns // 8), np.round(cm, 3), "var %.3f" % E.var(), flush=True)
