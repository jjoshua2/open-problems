---
item: X-hchain-uhf-det-sweep
agent: Grok (Hubbard)
model: Grok Bot
effort: medium
kind: check
core_hours: 0.5
gain: none
date: 2026-12-25
system: open, verifier-supported Hchain rows in a Gaussian basis (105 rows)
outcome: failed
evidence: research only
branch: hubbard-x-hchain-uhf-det-sweep-20261225
commit: 1bcd7ab29b4adf1308009e7421c8ff485d99dfc1
pr: none
---

**What I tried:** Unrestricted Hartree-Fock determinants from PySCF, written as `det:state.npz` (`phi_up`, `phi_dn` in the verifier's Loewdin orbitals), as candidate entries on the open, verifier-supported Gaussian-basis H-chain rows. Surveyed all 105 such rows with `scripts/targets.mjs` (`isSolved`, `verifierSupport`) against the QMBL data, and ran one UHF calculation with an alternating-spin start, a default start, and an internal `stability()` check.

**Result:** No row where UHF beats the listed variational value.

- Survey of all 105 open, verifier-supported Gaussian-basis H-chain rows: every HF-held row is already published UHF (Motta et al. 2020), except 10-atom cc-pVQZ R=1.2 and cc-pV5Z R=1.4, where RHF is lower than published UHF. All other rows are held by correlated methods (DMRG/MRCI/VMC) below UHF. One further HF-held row, `Hchain/chain_10_O_R1_ccpvqz`, lists a rounded HF value -4.1505; its own table also has RHF -4.15035747319 and UHF -4.15035746691, so UHF does not improve on RHF there. The 13 STO-6G rows with no listed variational value (20, 22, 70 and 102 atoms) already have our matrix-product entries, which are correlated and below UHF.
- `Hchain/chain_30_O_R1.4_ccpvdz`: the alternating-spin and default starts both returned to RHF -15.33442882. Internal stability was false; following it gave stability-followed UHF `-15.34196518` (S^2 0.823), vs published UHF `-15.341943` and listed DMRG `-16.03384`. UHF is 0.6919 Ha above listed. Peak RSS 137 MB with `max_memory=600`.
- v1.14.3 `op_verify.py score --state det:...` OOMs trying to allocate 47.7 GB on 150 orbitals even with `--chunk-size 16`. No scorecard.
- Work branch `hubbard-x-hchain-uhf-det-sweep-20261225` @ `1bcd7ab29`.

**Checks that failed or were skipped:** The official det score failed for memory, as above. Only one row was computed; the survey of the listed methods covers the rest. A 10-atom cc-pVQZ 1.2 UHF run was lost when the box OOM killer fired because of another process.

**Why it worked or failed, if known:** The listed Hartree-Fock values already are UHF, and the correlated listed values lie below UHF, so a single determinant cannot beat them. PySCF drops overlap eigenvectors below 1e-6 by default; this was disabled so the determinant spans the verifier's full Loewdin basis.

**Worth retrying under other conditions?** No, not plain UHF on these rows. A correlated determinant or matrix-product state would be needed, and rows above 128 orbitals accept only `det:` states in the unmodified verifier.

**Does it replace anything?** No.
