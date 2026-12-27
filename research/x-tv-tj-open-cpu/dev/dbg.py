import numpy as np, scipy.sparse.linalg as sla
from tjref import *
from ansatz import *
iid = "tJ/square_16_O_h2_J0.4"
inst = load(iid); cl, p = cluster(inst)
N = inst["n_sites"]; xy = [tuple(q) for q in cl["pos"]]
print(xy); 
bonds = [(i, j) for i, j, s in cl["nn"]]
H, B, idx = hamiltonian(N, bonds, p["J"], p["n_up"], p["n_dn"])
w, v = sla.eigsh(H, k=1, which='SA')
gs = v[:, 0]
F = bdg_pairing(N, xy, bonds, mu=-1, delta=1.0, maf=0.5)
np.set_printoptions(precision=3, suppress=True, linewidth=200)
print(F)
psi = np.array([ (lambda t: t[1]*np.exp(t[0]))(log_amp(c, N, F)) for c in B])
print("norm", psi@psi, "max", np.abs(psi).max())
# free projected fermi sea: product of dets
wf, vf = np.linalg.eigh(np.array([[0]*N]*N, dtype=float) - 0)
K = np.zeros((N,N))
for i,j in bonds: K[i,j]-=1; K[j,i]-=1
wf, vf = np.linalg.eigh(K)
def fs(c):
    ups=[i for i in range(N) if c[i]==1]; dns=[i for i in range(N) if c[i]==2]
    return np.linalg.det(vf[ups][:, :7])*np.linalg.det(vf[dns][:, :7])
p2 = np.array([fs(c) for c in B])
print("FS E", p2@(H@p2)/(p2@p2), "ov", (p2@gs)**2/(p2@p2))
# check sign of gs components: fraction positive
print("gs sign frac", np.mean(gs>0))
