import numpy as np, importlib, sys
import host, jastrow as J
from hub import bonds, adjacency
A, N = host.pad_adj(adjacency(64, bonds(4, 16)))
C, nc = J.classes()
def kr(mod, nf, up, dn):
    E = importlib.import_module(mod)
    d = np.load(f"orb_uhf_{nf}.npz"); Mu, Md = d["Mu"], d["Md"]
    g, Vc, Vs = J.mats(np.load(f"jastrow_uhf_{nf}.npz")["theta"], C, nc)
    r, ncf, err = E.krylov(up, dn, A, N, Mu, Md, Vc, Vs, g, 2.0, 1500000)
    return r, ncf, err
for f in ('bad32.npz','bad32b.npz','bad32c.npz'):
    b = np.load(f)
    for mod in ('engine_prefix_fallback_buggy','engine'):
        try:
            r, ncf, err = kr(mod, 32, np.uint64(b['up']), np.uint64(b['dn']))
            print(f, mod, np.array2string(r, precision=8), ncf, err)
        except Exception as ex:
            print(f, mod, 'ERR', ex)
for nf in (26, 28, 30, 32):
    st = np.load(f"state_uhf_{nf}_seed11.npz")
    up = np.uint64(int(st["up"]) % 2**64); dn = np.uint64(int(st["dn"]) % 2**64)
    a = kr('engine_prefix_fallback_buggy', nf, up, dn); b = kr('engine', nf, up, dn)
    print(nf, 'max diff', np.abs(a[0]-b[0]).max(), a[1], b[1])
