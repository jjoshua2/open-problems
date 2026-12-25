"""H4 miss per triple as in small.py, with the point group and singlet symmetry used in the full CI."""
import sys, time
from pyscf import gto, scf, fci, ao2mo
from heis import h2
h4 = -1.616025403784439
b = sys.argv[1]
for R in [float(r) for r in sys.argv[2].split(",")]:
    t = time.time(); a = h2(R, b); J = a[1]-a[0]; V = (a[0]+3*a[1])/4+1
    m = gto.M(atom=[("H", (0, 0, R*i-1.5*R)) for i in range(4)], unit="B", basis=b, symmetry="D2h", verbose=0, max_memory=6000)
    mf = scf.RHF(m).run(); c = mf.mo_coeff; k = c.shape[1]
    s = fci.direct_spin0_symm.FCI(m); s.conv_tol = 1e-8; s.max_cycle = 100; s.pspace_size = 400; s.wfnsym = "Ag"; s.orbsym = scf.hf_symm.get_orbsym(m, c)
    e = s.kernel(c.T@mf.get_hcore()@c, ao2mo.kernel(m, c), k, 4)[0]+m.energy_nuc()
    print(b, "R %.1f S %.7f T %.7f H4 %.7f miss per triple %.7f converged %s %.0fs" % (R, a[0], a[1], e, (e-(-2+3*V+J*h4))/2, s.converged, time.time()-t), flush=True)
