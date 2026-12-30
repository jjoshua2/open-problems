import sys, numpy as np
from pyscf import gto, scf, dft
R,n=float(sys.argv[1]),int(sys.argv[2]); xc=sys.argv[3]
bas=gto.basis.parse("""H S
13.01 0.019685
1.962 0.137977
0.4446 0.478148
H S
0.122 1.0
H S
0.03 1.0
H P
0.727 1.0
H P
0.141 1.0
H P
0.04 1.0
""")
inner=gto.basis.parse("""H S
13.01 0.019685
1.962 0.137977
0.4446 0.478148
H S
0.122 1.0
H P
0.727 1.0
"""); outer=gto.basis.parse("""H S
0.12 1.0
H S
0.035 1.0
H P
0.14 1.0
H P
0.04 1.0
""")
gh=np.arange(-1,(n-1)*R/2.2+1.01)*2.2
m=gto.M(atom=[("H1",(0,0,i*R)) for i in range(n)]+[("ghost-H2",(0,0,z)) for z in gh],unit="B",basis={"H1":inner,"ghost-H2":outer},verbose=0)
mf=(scf.RHF(m) if xc=="hf" else dft.RKS(m,xc=xc)); mf=scf.addons.remove_linear_dep_(mf,1e-6); mf=mf.density_fit(auxbasis='weigend'); mf.max_cycle=40; mf.conv_tol=1e-6; mf.level_shift=.05; mf.kernel()
c=mf.mo_coeff;  
with m.with_common_orig((0,0,0)): xx=m.intor("int1e_rr").reshape(3,3,m.nao,m.nao)
rho=np.einsum("pi,pq,qi->i",c,xx[0,0]+xx[1,1],c)**.5; x1=np.einsum("pi,pq,qi->i",c,xx[0,0],c); y1=np.einsum("pi,pq,qi->i",c,xx[1,1],c)
print(f"R {R} N {n} {xc} E/N {mf.e_tot/n:.5f} conv {mf.converged}")
print(" ".join(f"{'*' if i<n//2 else ''}{mf.mo_energy[i]:.3f}/{rho[i]:.2f}{'pi' if abs(x1[i]-y1[i])>.1*rho[i]**2 else ''}" for i in range(n//2-5,n//2+5)))
