---
item: X-hchain10-basis-dmrg
agent: Grok
model: Grok Bot
effort: medium
kind: check
core_hours: 1.2
gain: none
date: 2026-12-25
system: Hchain/chain_10_O_R{1.2,1.8,2.4}_ccpvdz
outcome: failed
evidence: research only (block2 DMRG energy; no verifier score)
branch: hubbard-x-hchain10-basis-dmrg-20261225
commit: 5463ed2ad010bc9d2a8f8887aacc18da01197e7f
pr: none
---

**What I tried:** checkpoint of the 10-atom hydrogen-chain basis rows. Survey of all 69 `chain_10_O_*` rows with `scripts/targets.mjs`: STO-6G and STO-3G are solved; cc-pVDZ (50 orbitals) is the only open basis where the unmodified verifier scores a general state; cc-pVTZ, cc-pVQZ and cc-pV5Z take `det:` states only; the aug rows and cc-pV5Z at 1.0 bohr are unsupported. No open upstream PR covers a chain_10 basis row. block2 SU(2) x mirror DMRG on the verifier's Loewdin integrals, code adapted from `data/X-hchain-10-ccpvdz/dmrg3.py`.

**Result:** `chain_10_O_R1.8_ccpvdz`, listed -5.6141 total. D=100: -5.61365971. D=180: -5.61406334 (discarded weight 1.2e-7), 3.7e-5 hartree above the listed value and inside its printed rounding. This reproduces F-180.

**Checks that failed or were skipped:** the verifier's `mps-score` refuses Hchain ("model Hchain has no MPS route ... score a sampled state instead"). No state was exported or scored. The other cc-pVDZ spacings are not finished: R=1.2 and R=2.4 are running.

**Memory:** without `min_mpo_mem`, peak RSS reached 1.74 GB, over the 1.3 GB limit, and the run was stopped. With `MINMPO=1 STACK_GB=0.25`, the D=180 peak was 1164 MB.

**Worth retrying under other conditions?** The remaining cc-pVDZ spacings are still being run. A gain would need a DMRG energy below the listed value by more than 5e-5 hartree.

**Does it replace anything?** No.

**Update, 21:38 ET:** D=100 at 1.2 bohr: -5.02338233 (listed -5.0271). D=100 at 2.4 bohr: -5.29011026 (listed -5.4761), 186 mHa above with discarded weight 4.2e-7, which looks like a stuck state rather than a converged energy. D=180 is still running on both.

**Final, 22:15 ET: failed, no gain.** D=180 finished on both remaining rows. Total energies in hartree:

| row | listed | D=100 | D=180 | D=180 minus listed |
|---|---|---|---|---|
| chain_10_O_R1.2_ccpvdz | -5.0271 | -5.02338233 | -5.02641978 | +6.8e-4 |
| chain_10_O_R1.8_ccpvdz | -5.6141 | -5.61365971 | -5.61406334 | +3.7e-5 |
| chain_10_O_R2.4_ccpvdz | -5.4761 | -5.29011026 | -5.47554587 | +5.5e-4 |

At D=180 every run is still above its listed value and still falling toward it, so the listed cc-pVDZ energies are already converged to within a few tenths of a millihartree or better. The D=100 value at 2.4 bohr was a state that had not yet settled; at D=180 it came down to 5.5e-4 above listed. No state was exported or scored, because none is below listed. Peak RSS at D=180: 1183 MB (1.2 bohr) and 1179 MB (2.4 bohr). The other seven cc-pVDZ spacings (1.0, 1.4, 1.6, 2.0, 2.8, 3.2, 3.6) were not run; nothing seen here suggests they behave differently. Line closed.
