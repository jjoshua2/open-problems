---
item: X-bcc27-polarized-records
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/bcc_27_P_27_0_30 (polarized 3D bcc, 27 electrons, rs 30)
outcome: inconclusive
evidence: own sampling
branch: hubbard-x-bcc27-polarized-records-20261224
commit: 0809b661492caf5b4bdb9673dbbae9018888ad82
pr: none
---

**What I tried:** Slater-Jastrow-backflow for the untouched polarized bcc 27-electron cell, with smooth minimum-image distances (C2 cutoff), repulsive parallel-spin cusp, periodic pair and k-space Jastrow, periodic backflow. Three-body terms were coded with the per-electron 2 tanh(w/2) cap but kept at zero: with them free, capped SR blew up. Checked before training: bare Slater kinetic energy equals sum |k|^2/2 to 4.5e-16 Ha; the potential is the verifier's own Ewald (v1.14.3); the kinetic estimator matched jax.hessian after a missing factor 1/2 was fixed. The Fermi sea is open shell (8 of 24 plane waves in the third shell).

**Result:** rs 30, listed -22541(5) uHa/e, projected -22562. Candidate = parameters before SR update 14 (scan/b_it14.npz). Own VMC, 64 chains: -22612.7 +- 44.9 (seed 5) and -22691.7 +- 30.2 (seed 9, split R-hat 1.013). Crowded starts: 0.3 gave -22700.0 +- 30.9, 0.15 gave -22671.6 +- 33.4, consistent with uniform. About 70 to 150 uHa/e below the listed value in our own sampling, but the neighbouring iterates gave -22405.7 +- 39.4 (it13) and -22414.5 +- 45.1 (it15), so the candidate is fragile. Initial cusp-only state: -22167.3 +- 45.3. Packaged JAX state passed logpsi-check (1.6e-13). Verifier v1.14.3 seed 1 started at 07:07 ET and had not finished at checkpoint time. Outcome inconclusive until the verifier and more samples settle it.

**Checks that failed or were skipped:** verifier score not finished; rs 70, 90, 10, 50, 5, 2, 3 not started; crystal orbitals not tested.

**Why it worked or failed, if known:** SR steps were large and noisy (training errors 80-130 uHa/e), so good iterates sit between bad ones.

**Worth retrying under other conditions?** Yes: rerun VMC of it14 with more samples, finish the verifier, then smaller SR steps with three-body terms added slowly, and warm-start the other rs.

**Does it replace anything?** No.
