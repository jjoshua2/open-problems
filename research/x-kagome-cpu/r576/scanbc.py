import numpy as np, dirac, sys
for bc1 in (0, 1):
    for bc2 in (0, 1):
        if (bc1, bc2) == (0, 0) or (bc1, bc2) == (0, 1):
            pass
        d, e, v, gap = dirac.spectrum(bc1, bc2)
        n = d["N"] // 2
        print(f"bc {bc1}{bc2} gap {gap:.6f} E_fs/site {2*e[:n].sum()/d['N']/4:.6f} near0 {np.sum(np.abs(e)<0.05)}", flush=True)
        np.savez(f"mf_{bc1}{bc2}.npz", h=d["h"], bonds=np.array(d["bonds"]), sign=d["sign"], e=e, v=v)
