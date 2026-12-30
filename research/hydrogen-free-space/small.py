"""Misses of the H2-only spin rule for H3 and H4 chains, full CI in cc-pVTZ (H2 in the same basis)."""
import sys, numpy as np, time
from pyscf import gto, scf, fci, ao2mo
from heis import h2
h3, h4 = -1., -1.616025403784439   # open Heisenberg chains of 3 (S=1/2) and 4 (S=0)
def E(n, R, basis):
    m = gto.M(atom=[("H", (0, 0, R*i)) for i in range(n)], unit="B", basis=basis, spin=n % 2, verbose=0, max_memory=6000)
    mf = scf.RHF(m).run() if n % 2 == 0 else scf.ROHF(m).run(); c = mf.mo_coeff; k = c.shape[1]
    s = fci.direct_spin1.FCI(); s.conv_tol = 1e-8; s.max_cycle = 200; s.pspace_size = 300; fci.addons.fix_spin_(s, ss=.75 if n % 2 else 0)
    return s.kernel(c.T@mf.get_hcore()@c, ao2mo.kernel(m, c), k, m.nelec)[0]+m.energy_nuc()
b = sys.argv[1]
for R in [float(r) for r in sys.argv[2].split(",")]:
    t = time.time(); a = h2(R, b); J = a[1]-a[0]; V = (a[0]+3*a[1])/4+1; o = [R, a[0], a[1]]
    for n, e in ((3, h3), (4, h4)): x = E(n, R, b); o += [x, (x-(-n/2+(n-1)*V+J*e))/(n-2)]
    print(b, "R %.1f  S %.7f T %.7f  H3 %.7f miss per triple %.7f  H4 %.7f miss per triple %.7f" % tuple(o), "%.0fs" % (time.time()-t), flush=True)
