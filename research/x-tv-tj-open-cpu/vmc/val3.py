import numpy as np, ctypes
from tjvmc import *
from tjref import hamiltonian
Lx, Ly, nh = 3, 4, 2
xy, bonds = geometry(Lx, Ly); N = Lx*Ly; nu = nd = 5
H, B, bi = hamiltonian(N, bonds, 0.4, nu, nd); Hd = H.tocsr()
OU, OD = af_orbitals(N, xy, bonds, 0.0, nu, nd)
def base(c):
    return np.linalg.det(OU[[i for i in range(N) if c[i]==1]]) * np.linalg.det(OD[[i for i in range(N) if c[i]==2]])
psi = np.array([base(c) for c in B])
EL = (Hd @ psi) / psi
m = psi @ (Hd @ psi) / (psi @ psi)
c1, c2 = -0.08, 0.004
psi1 = psi * (1 + c1 * (EL - m) + c2 * (EL - m) ** 2)
E1 = psi1 @ (Hd @ psi1) / (psi1 @ psi1)
El1 = (Hd @ psi1) / psi1
write_params("p_ls.bin", N, nu, nd, 0, bonds, c1=c1, c2=c2, eshift=m, OU=OU, OD=OD); init("p_ls.bin")
w = 0; wl = 0
for k, c in enumerate(B):
    if abs(psi[k]) < 1e-12: continue
    lr, sg = logpsi_codes(c)
    if abs(psi1[k]) > 1e-14:
        w = max(w, abs(sg*np.exp(lr) / psi1[k] - (sg*np.exp(lr) / psi1[k]) ) )
        rr = sg * np.exp(lr) / psi1[k]
        wl = max(wl, abs(rr / (np.sign(psi1[np.argmax(np.abs(psi1))]) and 1) ))
    e = eloc(c)
    if abs(psi1[k]) > 1e-10 * np.abs(psi1).max():
        wl = max(wl, abs(e - El1[k]))
# ratio consistency
rr = []
for k, c in enumerate(B):
    lr, sg = logpsi_codes(c)
    if abs(psi1[k]) > 1e-9: rr.append(sg*np.exp(lr)/psi1[k])
rr = np.array(rr)
print(f"LS poly exact E {E1:.9f}; ratio spread {rr.max()-rr.min():.2e}; max Eloc diff {wl:.2e}")
# VMC check
write_params("p_fs.bin", N, nu, nd, 0, bonds, OU=OU, OD=OD); init("p_fs.bin")
LIB.vmc_run(11, 64, 50, 400, 1, b"vmc_fs_3x4.txt")
print("exact FS", m)
init("p_ls.bin")
LIB.vmc_run(11, 64, 50, 400, 1, b"vmc_ls_3x4.txt")
