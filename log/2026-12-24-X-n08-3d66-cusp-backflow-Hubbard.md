---
item: X-n08-3d66-cusp-backflow
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D sc_66 (33+33), rs 1 and rs 5, entry Slater-Jastrow-backflow states
outcome: unresolved
evidence: own sampling
branch: hubbard-x-n08-3d66-cusp-backflow-20261224
commit: 3317ffda5013599ffadf28d189fbbc2ec5efb8d0
pr:
---

**What I tried:** N-08 follow-up. Checked the like-spin backflow contact slope of the sc_66 rs 1 entry (qmbl-heg3d-sc66-sjb) and rs 5 entry (b0a32c04). Both use eta = (r - L/2)^3 sum_{l=0..7} a_l r^l, so eta_par'(0) = 0 means a1 = 6 a0 / L. Built the minimal projection onto that constraint and ran VMC (32 chains, uniform and compressed starts) for the baseline and the projection, with correlated reweighting (ESS fraction 0.9998).

**Result:**
- Slope of eta_par at contact, analytic and finite difference agree: rs 1 eta'(0) = 0.01000911, rs 5 0.03487559. After projection the finite-difference slope is -1.2e-12 (rs 1) and -9.3e-14 (rs 5).
- Forced-contact probe of log|psi|, median like-spin slope (target 0.25): rs 1 baseline 0.26804, projected 0.24999993; rs 5 baseline 0.32120, projected 0.24999986. The added slope is +7% and +29% of the correct slope, not larger than it; the "larger than the correct slope" statement refers to patunz's published base parameters.
- rs 1 energy, projection minus baseline: -87 +/- 678 uHa/e combined (direct plus reweighted, 96 configurations per run, 4 runs); direct only -1416 +/- 952 uHa/e, but the projection's compressed start sits 2 mHa/e below its uniform start. Consistent with zero, as Q-14 found at 114 electrons.
- rs 5 energy: not evaluated. The VMC runs reached block 1 before box-wide OOM kills stopped all runs.

**Checks that failed or were skipped:** constrained refit (refit.py written, not run); rs 5 paired energies; log|psi| split R-hat 1.05 to 1.13 (short runs); kinetic balance not resolved (SE 60 to 130 mHa/e). No crowding: min nearest-neighbour distance >= 0.05 bohr.

**Worth retrying under other conditions?** Yes: resume the checkpointed VMC runs (runs/*/ckpt.pkl), evaluate rs 5, and run the constrained refit.

**Does it replace anything?** No.

## Continuation 2026-12-24 03:14-03:58 ET (commit 6448a782)
Resumed the checkpointed VMC runs one sc_66 process at a time (seq_vmc.sh). rs 5 now 17 blocks per run (proj compressed 24). Cross-start log|psi| split R-hat: rs 5 base 1.041, proj 1.048 (all blocks).
Only the two baseline-sampled rs 5 runs are evaluated so far (256 configs each, blocks >= 2):
- paired local proj - base: -767 +/- 199 (compressed), -709 +/- 156 (uniform) uHa/e.
- reweighted proj - base: +827 +/- 168 and +906 +/- 170 uHa/e, ESS fraction 0.54 and 0.53.
The two estimators disagree in sign because the local difference has heavy tails; the outlier configurations carry tiny reweighting weights. Unresolved until the projection-sampled runs are evaluated (evaluation was still running at wrap-up) . Baseline energy -76274 +/- 143 uHa/e. No crowding (min NN 0.74 bohr).
rs 1 not extended (-87 +/- 678 uHa/e unchanged). Constrained refit not run. Outcome: unresolved, claim kept open.
