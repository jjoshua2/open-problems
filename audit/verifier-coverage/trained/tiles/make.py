"""make.py be ORBITALS | make.py h TILE: a CI vector and its exact energy."""
import json, sys, time, os
import numpy as np
from pyscf import fci, scf, mcscf, ci
from qrec_verify import chem
if sys.argv[1] == "be":
    inst = json.load(open(os.path.expanduser("instances/Atom/Be_q0_s0_augccpcv5z.json"))); m = int(sys.argv[2])
    mol = chem.molecule(inst); S = mol.intor("int1e_ovlp")
    mf = scf.RHF(mol).run(conv_tol=1e-11); c = ci.CISD(mf).run()
    print("HF", mf.e_tot, "CISD", c.e_tot, "functions", mol.nao)
    occ, U = np.linalg.eigh(-c.make_rdm1()); print("occupations", np.round(-occ[:m + 6], 6))
    C, tiles, el = (mf.mo_coeff @ U)[:, :m], 1, (2, 2)
else:
    inst = json.load(open(os.path.expanduser("instances/Hchain/chain_30_O_R3.6_ccpvqz.json"))); m = int(sys.argv[2])
    mol = chem.molecule(inst); S = mol.intor("int1e_ovlp"); N = inst["n_sites"]
    lab = mol.ao_labels(fmt=False); C = np.zeros((mol.nao, N))
    k0 = [k for k, v in enumerate(lab) if v[0] == 0 and v[2].endswith("s")]          # the free atom's 1s orbital, on every atom
    ix = np.ix_(k0, k0); from scipy.linalg import eigh
    with mol.with_rinv_origin(mol.atom_coord(0)): V0 = -mol.intor("int1e_rinv")
    ev, v = eigh((mol.intor("int1e_kin") + V0)[ix], S[ix]); print("free atom", ev[0])
    for a in range(N): C[[k for k, q in enumerate(lab) if q[0] == a and q[2].endswith("s")], a] = v[:, 0]
    e, V = np.linalg.eigh(C.T @ S @ C); C = C @ (V / np.sqrt(e)) @ V.T
    tiles, el = N // m, (m // 2, m // 2)
np.savez(sys.argv[1] + "-orb.npz", orbitals=C)
t = time.time(); I = chem.integrals(chem.attach_orbitals(inst, C)); h, g = np.asarray(I["h"]), np.asarray(I["eri"]); print("integrals", round(time.time() - t), "s", h.shape, g.shape, flush=True)
n = h.shape[0]; g = g.reshape((n,) * 4) if g.size == n ** 4 else __import__("pyscf").ao2mo.restore(1, g, n)
blocks = [slice(k * m, k * m + m) for k in range(tiles)]
# one CI vector for every tile: the ground state of the middle tile in the mean field of its neighbours
b = blocks[tiles // 2]; D = np.zeros((n, n)); s = fci.direct_spin1.FCI(); s.conv_tol, s.max_cycle = 1e-11, 500
for it in range(8 if tiles > 1 else 1):
    J = np.einsum("pqrs,rs->pq", g, D) - .5 * np.einsum("prsq,rs->pq", g, D)
    e, c = s.kernel((h + J)[b, b], g[b, b, b, b], m, el)
    d1, d2 = s.make_rdm12(c, m, el); D = np.zeros((n, n))
    for q in blocks: D[q, q] = d1 if q != b else 0
D = np.zeros((n, n))
for q in blocks: D[q, q] = d1
E = I["e_nuc"] + np.sum(h * D)
for q in blocks: E += .5 * np.sum(g[q, q, q, q] * d2)
for a in blocks:
    for q in blocks:
        if a != q: E += .5 * np.sum(np.einsum("pqrs,rs->pq", g[a, a, q, q], d1) * d1) - .25 * np.sum(np.einsum("prsq,rs->pq", g[a, q, q, a], d1) * d1)
print(inst["instance_id"], "exact energy of the state", repr(E), "per site", E / inst["n_sites"], "vector", c.shape)
np.savez(sys.argv[1] + ".npz", c=c, shape=np.array([m, *el]))
json.dump(dict(energy=E, per_site=E / inst["n_sites"]), open(sys.argv[1] + ".json", "w"))
