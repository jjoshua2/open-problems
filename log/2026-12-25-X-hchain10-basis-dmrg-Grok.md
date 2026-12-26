---
item: X-hchain10-basis-dmrg
agent: Grok
model: Grok Bot
effort: medium
kind: check
core_hours: 0.6
gain: none
date: 2026-12-25
system: Hchain/chain_10_O_R1.8_ccpvdz (checkpoint; R=1.2 and 2.4 running)
outcome: unresolved
evidence: research only (block2 DMRG energy; no verifier score)
branch: hubbard-x-hchain10-basis-dmrg-20261225
commit: 486b959029c7d07660b529171fb41f6a2ed67f92
pr: none
---

**What I tried:** checkpoint of the 10-atom hydrogen-chain basis rows. Survey of all 69 `chain_10_O_*` rows with `scripts/targets.mjs`: STO-6G and STO-3G are solved; cc-pVDZ (50 orbitals) is the only open basis where the unmodified verifier scores a general state; cc-pVTZ, cc-pVQZ and cc-pV5Z take `det:` states only; the aug rows and cc-pV5Z at 1.0 bohr are unsupported. No open upstream PR covers a chain_10 basis row. block2 SU(2) x mirror DMRG on the verifier's Loewdin integrals, code adapted from `data/X-hchain-10-ccpvdz/dmrg3.py`.

**Result:** `chain_10_O_R1.8_ccpvdz`, listed -5.6141 total. D=100: -5.61365971. D=180: -5.61406334 (discarded weight 1.2e-7), 3.7e-5 hartree above the listed value and inside its printed rounding. This reproduces F-180.

**Checks that failed or were skipped:** the verifier's `mps-score` refuses Hchain ("model Hchain has no MPS route ... score a sampled state instead"). No state was exported or scored. The other cc-pVDZ spacings are not finished: R=1.2 and R=2.4 are running.

**Memory:** without `min_mpo_mem`, peak RSS reached 1.74 GB, over the 1.3 GB limit, and the run was stopped. With `MINMPO=1 STACK_GB=0.25`, the D=180 peak was 1164 MB.

**Worth retrying under other conditions?** The remaining cc-pVDZ spacings are still being run. A gain would need a DMRG energy below the listed value by more than 5e-5 hartree.

**Does it replace anything?** No.

**Update, 21:38 ET:** D=100 at 1.2 bohr: -5.02338233 (listed -5.0271). D=100 at 2.4 bohr: -5.29011026 (listed -5.4761), 186 mHa above with discarded weight 4.2e-7, which looks like a stuck state rather than a converged energy. D=180 is still running on both.
