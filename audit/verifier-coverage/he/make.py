import numpy as np, mpmath as mp
from solve import solve
best=min(((solve(5,k)[0],k) for k in (2.2,2.3,2.4,2.5)),key=lambda e:e[0]); E,c,B=solve(5,best[1]); print(best[1],mp.nstr(E,14),len(c))
c=np.array([float(v/c[0]) for v in c]); np.savez("params.npz",**{"c":c,"k":np.float64(best[1])}); print(c)
