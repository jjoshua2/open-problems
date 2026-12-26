# X-hchain-uhf-det-sweep (checkpoint 2026-12-25 22:05 ET)

Survey of open Hchain Gaussian-basis rows from QMBL data via `scripts/targets.mjs` (`isSolved`, `verifierSupport`): `survey.tsv`.

Finding so far: on every verifier-supported open row whose listed variational value is a Hartree-Fock value, the listed value is already the published UHF (Motta et al. 2020), except 10 atoms cc-pVQZ at 1.2 bohr and cc-pV5Z at 1.4 bohr, where the listed RHF is below the published UHF. Rows held by DMRG, MRCI, LDMRG or VMC lie below UHF. So UHF is not an automatic win against the listed values.

Orbital convention for `det:state.npz`: `phi_up`, `phi_dn` are (n_orb, N_spin) in the verifier's Loewdin orbitals, phi_p = sum_mu chi_mu (S^-1/2)_mu,p (qrec_verify/chem.py). PySCF AO coefficients C are transformed as phi = S^+1/2 C.

Trap found: PySCF's default SCF drops overlap eigenvectors below 1e-6 (`scf.hf.overlap_zero_eigenvalue_threshold`). On 10 atoms cc-pVQZ at 1.2 bohr that removes 3 vectors and moves RHF from -4.88271059 (full space) to -4.88268257. `uhf_one.py` sets `remove_overlap_zero_eigenvalue = False`.

Smoke test, 10 atoms STO-6G 2.8 bohr (solved row, convention check only): AFM UHF -4.91182602, default guess falls back to RHF -4.65842792.

Running: 10 atoms cc-pVQZ 1.2 bohr UHF (AFM + default + stability).
