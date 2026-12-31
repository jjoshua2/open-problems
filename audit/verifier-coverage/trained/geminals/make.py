"""python make.py INSTANCE OUT.npz: core and valence geminal of Be, optimised by turns, with the closed-form energy."""
import sys, time
import numpy as np, scipy.linalg as sl
from pyscf import scf, ao2mo, lib
from scipy.sparse.linalg import LinearOperator, eigsh
from qrec_verify import chem, instance as I
inst = I.load(sys.argv[1]); mol = chem.molecule(inst); mf = scf.RHF(mol).run(conv_tol=1e-11); C, n = mf.mo_coeff, mol.nao
K = mol.nelectron // 2
print("RHF", mf.e_tot, "functions", n, flush=True)
# disjoint subspaces: the virtual orbitals sorted by <r^2>, the tight ones to the core pair
V = C[:, K:]; r2 = V.T @ mol.intor("int1e_r2") @ V; w, U = np.linalg.eigh(r2); V = V @ U
nc = int(sys.argv[3]) if len(sys.argv) > 3 else 80
B = [np.hstack([C[:, :1], V[:, :nc]]), np.hstack([C[:, 1:2], V[:, nc:]])]
h0 = mf.get_hcore()
def eri_of(B): m = B.shape[1]; return ao2mo.restore(1, ao2mo.kernel(mol, B), m)
E2 = [eri_of(b).transpose(0, 2, 1, 3).reshape(b.shape[1] ** 2, -1).copy() for b in B]       # (pq, rs) -> (pr|qs)
print("integrals", flush=True)
def field(D):                                               # of the other geminal's density (spin-summed) on one electron: 
    J, Kx = mf.get_jk(dm=D); return J - 0.5 * Kx
G = [np.zeros((b.shape[1],) * 2) for b in B]
for g in G: g[0, 0] = 1
for it in range(30):
    old = getattr(sys, "last", 0)
    for k in (0, 1):
        o = 1 - k; Do = 2 * B[o] @ (G[o] @ G[o].T) @ B[o].T
        h = B[k].T @ (h0 + field(Do)) @ B[k]; m = len(h); W = E2[k]
        def act(v):
            g = v.reshape(m, m); g = (g + g.T) / 2
            return (h @ g + g @ h + (W @ g.ravel()).reshape(m, m)).ravel()
        d = np.diag(h); dia = (d[:, None] + d[None]).ravel() + np.diag(W)
        conv, e, v = lib.davidson1(lambda vs: [act(v) for v in vs], [G[k].ravel()], lib.make_diag_precond(dia, 0.05), nroots=1, tol=1e-11, max_cycle=200, max_space=25)
        v = np.array(v).T
        g = v[:, 0].reshape(m, m); g = (g + g.T) / 2; G[k] = g / np.linalg.norm(g)
        eo = 2 * np.sum((B[o].T @ h0 @ B[o]) * (G[o] @ G[o].T)) + G[o].ravel() @ (E2[o] @ G[o].ravel())
        total = e[0] + eo + mol.energy_nuc()
    print(it, total, flush=True)
    if abs(total - old) < 1e-9: break
    sys.last = total
# Loewdin orbitals: C_low = S^-1/2, coefficients S^1/2 B
S = mol.intor("int1e_ovlp"); w, U = np.linalg.eigh(S); half = (U * np.sqrt(w)) @ U.T
low = [half @ b for b in B]
Gl = np.array([l @ g @ l.T for l, g in zip(low, G)])
np.savez(sys.argv[2], G=Gl, energy=total); print("energy", total)
