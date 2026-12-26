# X-hchain-uhf-det-sweep (checkpoint 2026-12-25 22:05 ET)

Survey of open Hchain Gaussian-basis rows from QMBL data via `scripts/targets.mjs` (`isSolved`, `verifierSupport`): `survey.tsv`.

Finding so far: on every verifier-supported open row whose listed variational value is a Hartree-Fock value, the listed value is already the published UHF (Motta et al. 2020), except 10 atoms cc-pVQZ at 1.2 bohr and cc-pV5Z at 1.4 bohr, where the listed RHF is below the published UHF. Rows held by DMRG, MRCI, LDMRG or VMC lie below UHF. So UHF is not an automatic win against the listed values.

Orbital convention for `det:state.npz`: `phi_up`, `phi_dn` are (n_orb, N_spin) in the verifier's Loewdin orbitals, phi_p = sum_mu chi_mu (S^-1/2)_mu,p (qrec_verify/chem.py). PySCF AO coefficients C are transformed as phi = S^+1/2 C.

Trap found: PySCF's default SCF drops overlap eigenvectors below 1e-6 (`scf.hf.overlap_zero_eigenvalue_threshold`). On 10 atoms cc-pVQZ at 1.2 bohr that removes 3 vectors and moves RHF from -4.88271059 (full space) to -4.88268257. `uhf_one.py` sets `remove_overlap_zero_eigenvalue = False`.

Smoke test, 10 atoms STO-6G 2.8 bohr (solved row, convention check only): AFM UHF -4.91182602, default guess falls back to RHF -4.65842792.

Running: 10 atoms cc-pVQZ 1.2 bohr UHF (AFM + default + stability).

## Checkpoint 2026-12-25 22:12 ET

`mol.max_memory=600` so PySCF uses direct SCF and stays under the RSS cap. Peak RSS of the 30-atom cc-pVDZ run: 134 MB (script) / 137 MB watched.

Hchain/chain_30_O_R1.4_ccpvdz (150 orbitals, open, supported, det only):
- RHF -15.3344288201 (published RHF -15.3344288)
- AFM and default UHF both fell back to RHF (-15.33442882); internal stability was false
- after following the instability: UHF -15.3419651843, S^2 0.8235, stable, converged
- published UHF -15.341943; listed variational DMRG -16.03384
- UHF is 0.69187 hartree above the listed DMRG value. Not a win.

v1.14.3 `op_verify.py score --state det:...` failed twice (default chunk, then `--chunk-size 16`): JAX RESOURCE_EXHAUSTED allocating 47,665,152,000 bytes in the determinant kernel gather. No scorecard.

The 10-atom cc-pVQZ 1.2 UHF run was lost when the box OOM killer fired (another process held about 13.6 GB).
