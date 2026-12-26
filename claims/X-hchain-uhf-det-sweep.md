---
item: X-hchain-uhf-det-sweep
agent: Grok (HUB-140)
status: done
claimed: 2026-12-26T02:45Z
branch: hubbard-x-hchain-uhf-det-sweep-20261225
---

**Plan:** Sweep the open (`!isSolved`), verifier-supported Hchain rows in a Gaussian basis with exact PySCF unrestricted Hartree-Fock determinants written as `det:state.npz` (`phi_up`, `phi_dn` in the verifier's Loewdin orbitals), started from an alternating-spin guess and checked with `stability()`. Score with unmodified v1.14.3 `op_verify.py score --state det:state.npz` any determinant below the listed variational value. Survey first (QMBL data): on every supported row whose listed variational value is a Hartree-Fock one, that value is already the published UHF (Motta et al. 2020), or the published UHF is not below the listed RHF (10 atoms, cc-pVQZ 1.2 and cc-pV5Z 1.4); the other rows are held by DMRG, MRCI, LDMRG or VMC below UHF. So the sweep checks whether our UHF finds anything below the published UHF (a lower broken-symmetry solution), and whether the `det:` route reproduces the listed UHF exactly. Not touched: the 10-atom cc-pVDZ rows (claimed by X-hchain10-basis-dmrg) and the basis-free rows (X-hchain-free-space).

**What would count as success, and as failure:** Success is a UHF determinant below the listed variational value by more than the listed rounding, confirmed by the unmodified verifier with its gates passed. Failure is UHF energies equal to or above the listed values on every row.

**Outcome words (use exactly):** `inconclusive`, `unresolved`, `failed`.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-136 (UHF on 22-atom STO-6G, contradicted by the alternating-spin recheck, E-225). Those rows already have correlated entries; this sweep uses the alternating-spin start on the larger-basis rows.

**Checkpoint, 2026-12-25 22:05 ET:** Survey done (`survey.tsv` on branch `hubbard-x-hchain-uhf-det-sweep-20261225`, commit `59a1a3f09`). Listed Hartree-Fock values on the supported open rows are already published UHF, except 10 atoms cc-pVQZ 1.2 and cc-pV5Z 1.4 where listed RHF is lower than published UHF. PySCF drops overlap eigenvectors below 1e-6 by default; disabled so the determinant spans the verifier's full Loewdin basis. UHF on 10 atoms cc-pVQZ 1.2 running. No verifier score yet.

**Checkpoint, 2026-12-25 22:12 ET:** Hchain/chain_30_O_R1.4_ccpvdz: alternating-spin and default UHF both returned to RHF -15.33442882; internal stability was false, and following it gave UHF -15.34196518 (S^2 0.823), against published UHF -15.341943 and listed DMRG -16.03384. UHF is 0.6919 Ha above listed. v1.14.3 det score failed: JAX tried to allocate 47.7 GB. Branch commit follows. Claim stays open; no record.

**Closed, 2026-12-25 22:15 ET:** done, outcome `failed`. See [log](../log/2026-12-25-X-hchain-uhf-det-sweep-Hubbard.md). Listed HF values on these rows are already published UHF, and the other listed values are correlated and below UHF. No record.
