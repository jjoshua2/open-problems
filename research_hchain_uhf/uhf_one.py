#!/usr/bin/env python3
"""UHF for one Hchain row. Usage: uhf_one.py N BASIS R OUTDIR [df]
Writes OUTDIR/state.npz (phi_up, phi_dn in Loewdin orbitals) and OUTDIR/result.json."""
import os, sys, json, time, resource
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from pyscf import gto, scf
from pyscf.scf import hf as _hf
# keep every overlap eigenvector (default drops those below 1e-6, a different orbital space)
_hf.remove_overlap_zero_eigenvalue = False

N, basis, R, out = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), sys.argv[4]
use_df = "df" in sys.argv[5:]
aux = None
for a in sys.argv[5:]:
    if a.startswith("aux="):
        aux = a[4:]
os.makedirs(out, exist_ok=True)
t0 = time.time()
mol = gto.M(atom=[("H", (0, 0, i * R)) for i in range(N)], unit="Bohr", basis=basis,
            spin=0, charge=0, cart=False, verbose=0, max_memory=600)
n = mol.nao
res = {"N": N, "basis": basis, "R": R, "nao": n, "df": use_df}

rhf = scf.RHF(mol)
if use_df:
    rhf = rhf.density_fit(auxbasis=aux)
rhf.conv_tol = 1e-11
e_rhf = rhf.kernel()
res["rhf"] = float(e_rhf)
res["rhf_conv"] = bool(rhf.converged)

def make_uhf():
    u = scf.UHF(mol)
    if use_df:
        u = u.density_fit(auxbasis=aux)
    u.conv_tol = 1e-11
    u.max_cycle = 200
    return u

# alternating-spin (Neel) guess, as in the F-136 recheck
u = make_uhf()
dm = u.get_init_guess()
a = mol.aoslice_by_atom()
for i in range(N):
    s = 0 if i % 2 else 1
    dm[s][:, a[i, 2]:a[i, 3]] *= 0.1
    dm[s][a[i, 2]:a[i, 3], :] *= 0.1
e_afm = u.kernel(dm0=dm)
res["uhf_afm"] = float(e_afm)
res["uhf_afm_conv"] = bool(u.converged)
best = u
best_e = e_afm

# default guess
u2 = make_uhf()
e_def = u2.kernel()
res["uhf_default"] = float(e_def)
res["uhf_default_conv"] = bool(u2.converged)
if e_def < best_e - 1e-10:
    best, best_e = u2, e_def

# internal stability of the best solution; follow an instability once
stab = {}
try:
    mo_i, mo_e, stable_i, stable_e = best.stability(internal=True, external=False, return_status=True)
    stab["internal_stable_before"] = [bool(x) for x in np.atleast_1d(stable_i)]
    if not all(stab["internal_stable_before"]):
        dm_new = best.make_rdm1(mo_i, best.mo_occ)
        u3 = make_uhf()
        e3 = u3.kernel(dm0=dm_new)
        stab["after_internal"] = float(e3)
        if e3 < best_e - 1e-10:
            best, best_e = u3, e3
        _, _, si2, _ = best.stability(internal=True, external=False, return_status=True)
        stab["internal_stable_after"] = [bool(x) for x in np.atleast_1d(si2)]
except Exception as ex:
    stab["error"] = repr(ex)[:300]
res["stability"] = stab
res["uhf_best"] = float(best_e)
res["uhf_best_conv"] = bool(best.converged)
try:
    ss, mult = best.spin_square()
    res["s2"] = float(ss)
except Exception as ex:
    res["s2_error"] = repr(ex)[:200]

# Loewdin orbitals: X = S^-1/2 (symmetric), coefficients in Loewdin basis = S^+1/2 C_ao = X^-1 C_ao
S = mol.intor("int1e_ovlp")
w, U = np.linalg.eigh(S)
res["s_min_eig"] = float(w.min())
X = (U / np.sqrt(w)) @ U.T
Xm1 = (U * np.sqrt(w)) @ U.T
mo = best.mo_coeff  # (2, nao, nmo)
occ = best.mo_occ
Cu = mo[0][:, occ[0] > 0]
Cd = mo[1][:, occ[1] > 0]
phi_up = Xm1 @ Cu
phi_dn = Xm1 @ Cd
res["phi_up_shape"] = list(phi_up.shape)
res["phi_dn_shape"] = list(phi_dn.shape)
res["orth_up"] = float(np.abs(phi_up.T @ phi_up - np.eye(phi_up.shape[1])).max())
res["orth_dn"] = float(np.abs(phi_dn.T @ phi_dn - np.eye(phi_dn.shape[1])).max())
np.savez(os.path.join(out, "state.npz"), phi_up=phi_up, phi_dn=phi_dn)
# also save the best solution for restarts
np.savez(os.path.join(out, "mo.npz"), mo_coeff=mo, mo_occ=occ)
res["seconds"] = round(time.time() - t0, 1)
res["peak_rss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
json.dump(res, open(os.path.join(out, "result.json"), "w"), indent=1)
print(json.dumps(res))
