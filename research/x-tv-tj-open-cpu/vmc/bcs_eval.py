import numpy as np
from tjvmc import *
xy, bonds = geometry(8, 10); N = 80; nu = nd = 35
for mu in (-1.0, 0.0, 1.0):
    F = bdg_F(N, xy, bonds, mu=mu)
    p = f"runs/bcs_mu{mu}.bin"
    write_params(p, N, nu, nd, 1, bonds, F=F); init(p)
    print("BCS mu", mu, flush=True)
    LIB.vmc_run(11, 96, 60, 150, 1, f"runs/bcs_mu{mu}.txt".encode())
