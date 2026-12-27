
import numpy as np, sys
from tjvmc import *
from tjref import hamiltonian, basis
Lx, Ly, nh = 3, 4, 2
xy, bonds = geometry(Lx, Ly); N = Lx * Ly
nu = nd = (N - nh) // 2
H, B, bi = hamiltonian(N, bonds, 0.4, nu, nd)
Hd = H.tocsr()
def py_state(codes_list, fn):
    return np.array([fn(c) for c in codes_list])
def check(name, path, fn):
    init(path)
    psi_c = []; psi_p = []; worst_lp = 0; worst_el = 0
    psi_py = py_state(B, fn)
    # python local energy
    El_py = (Hd @ psi_py) / psi_py
    for k, c in enumerate(B):
        lr, sg = logpsi_codes(c)
        pc = sg * np.exp(lr)
        psi_c.append(pc)
        if psi_py[k] != 0:
            worst_lp = max(worst_lp, abs(lr - np.log(abs(psi_py[k]))))
            if np.sign(pc) != np.sign(psi_py[k]): worst_lp = max(worst_lp, 99)
    psi_c = np.array(psi_c)
    # relative amplitude agreement up to global scale: compare ratios
    for k, c in enumerate(B):
        if abs(psi_py[k]) < 1e-12 * np.abs(psi_py).max(): continue
        e = eloc(c)
        worst_el = max(worst_el, abs(e - El_py[k]))
    E = psi_py @ (Hd @ psi_py) / (psi_py @ psi_py)
    print(f"{name}: E {E:.9f}  max |dlogpsi| {worst_lp:.2e}  max |dEloc| {worst_el:.2e}", flush=True)

OU, OD = af_orbitals(N, xy, bonds, 0.0, nu, nd)
write_params("p_fs.bin", N, nu, nd, 0, bonds, OU=OU, OD=OD)
check("FS", "p_fs.bin", lambda c: np.linalg.det(OU[[i for i in range(N) if c[i]==1]]) * np.linalg.det(OD[[i for i in range(N) if c[i]==2]]))
rng = np.random.default_rng(1)
VHH = rng.normal(size=(N, N)) * 0.3; VHH = VHH + VHH.T
VSS = rng.normal(size=(N, N)) * 0.5; VSS = VSS + VSS.T
VHS = rng.normal(size=(N, N)) * 0.3
def jas(c):
    v = 0
    for i in range(N):
        for j in range(i+1, N):
            hi, hj = c[i]==0, c[j]==0
            v += VHH[i, j] * hi * hj
            if c[i] and c[j]:
                v += VSS[i, j] * (0.5 if c[i]==1 else -0.5) * (0.5 if c[j]==1 else -0.5)
            if hi and c[j]: v += VHS[i, j] * (0.5 if c[j]==1 else -0.5)
            if hj and c[i]: v += VHS[j, i] * (0.5 if c[i]==1 else -0.5)
    return np.exp(v)
write_params("p_fsj.bin", N, nu, nd, 0, bonds, OU=OU, OD=OD, VHH=VHH, VSS=VSS, VHS=VHS)
check("FS+J", "p_fsj.bin", lambda c: np.linalg.det(OU[[i for i in range(N) if c[i]==1]]) * np.linalg.det(OD[[i for i in range(N) if c[i]==2]]) * jas(c))
def jas2(c):
    v = 0
    for i in range(N):
        for j in range(i+1, N):
            v += VHH[i, j] * (c[i]==0) * (c[j]==0)
            if c[i] and c[j]: v += VSS[i, j] * (0.5 if c[i]==1 else -0.5) * (0.5 if c[j]==1 else -0.5)
    return np.exp(v)
F = bdg_F(N, xy, bonds, mu=0.0)
write_params("p_bcs.bin", N, nu, nd, 1, bonds, F=F, VHH=VHH, VSS=VSS)
check("BCS+J", "p_bcs.bin", lambda c: np.linalg.det(F[np.ix_([i for i in range(N) if c[i]==1], [i for i in range(N) if c[i]==2])]) * np.exp(sum(0 for _ in [0])) * jas2(c) )
