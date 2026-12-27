import numpy as np, json, sys
from tjvmc import *
Lx, Ly, nh = 8, 10, 10
xy, bonds = geometry(Lx, Ly); N = Lx * Ly; nu = nd = (N - nh) // 2
print("N", N, "nu", nu, "bonds", len(bonds))
res = {}
for maf in (0.0, 0.2, 0.4):
    OU, OD = af_orbitals(N, xy, bonds, maf, nu, nd)
    p = f"runs/fs_maf{maf}.bin"
    write_params(p, N, nu, nd, 0, bonds, OU=OU, OD=OD); init(p)
    print("FS maf", maf, flush=True)
    LIB.vmc_run(11, 128, 100, 300, 1, f"runs/fs_maf{maf}.txt".encode())
for mu in (-1.0, 0.0, 1.0):
    F = bdg_F(N, xy, bonds, mu=mu)
    p = f"runs/bcs_mu{mu}.bin"
    write_params(p, N, nu, nd, 1, bonds, F=F); init(p)
    print("BCS mu", mu, flush=True)
    LIB.vmc_run(11, 128, 100, 300, 1, f"runs/bcs_mu{mu}.txt".encode())
