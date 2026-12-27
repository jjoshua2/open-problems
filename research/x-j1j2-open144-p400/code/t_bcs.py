import numpy as np, fit, obcs
L=M=12
f0 = fit.bcs(L, M, 1, 1)
h = obcs.hop(L, M, True); D = obcs.pairing(L, M, True)
f, e = obcs.bdg(h, D)
print("sym", np.abs(f-f.T).max(), "ratio", np.median(f/f0), "corr", np.corrcoef(f.ravel(), f0.ravel())[0,1])
# try transpose conventions
print(np.abs(f/np.median(f/f0) - f0).max(), np.abs(f.T/np.median(f/f0) - f0).max())
