---
item: X-sc7-3d-records
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_7_P_7_0 at rs 1, 2, 5, 10, 20, 50, 100
outcome: unresolved
evidence: research only
branch: hubbard-x-sc7-3d-records-20261224
commit: 6ff03893d937df3f9de7f9a6355a04b6dcc19d61
pr: none
---

**What I tried:** Checkpoint only; the time limit came before any state was sampled. Read the listed sc_7 rows, checked upstream PRs (none mention sc_7), and built a real-space evaluator for plane-wave full-CI states of 7 polarized electrons, using Claude's fci.cpp with an eigenvector dump.

**Result:** No new energy. Listed values are stored as totals; per electron (Ha/e), with the record-book exact targets:

| rs | listed (Ha/e) | exact target | room (uHa/e) | CI cut 6 (81 waves) | CI cut 9 (123 waves) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.1203575(35) | 1.1203461(5) | 11.4 | 1.1205954640 | 1.120500744 |
| 2 | 0.110850(1) | 0.1108332(5) | 16.8 | 0.1110402495 | 0.110958650 |
| 5 | -0.0664225(5) | -0.0664418(37) | 19.3 | -0.0662946690 | -0.066359472 |
| 10 | -0.0531436(2.5) | -0.053173(11) | 29.4 | -0.0530505206 | -0.053109538 |
| 20 | -0.03226895(1.5) | -0.0322726(17) (joint fit) | 3.7 | -0.0321797310 | -0.032241967 |
| 50 | -0.01466089(0.15) | -0.0146618(23) | 0.9 | -0.0145356369 | -0.014606797 |
| 100 | -0.007746545(0.1) | -0.0077456(11) | listed below target | -0.0076093857 | -0.007673378 |

Plain CI up to 123 plane waves stays above the listed WAP-net values at every rs, so a CI state alone cannot win. Next step: CI times a Jastrow factor with the cusp, which supplies the missing high-momentum components.

**Checks that failed or were skipped:** No VMC energy, split R-hat, crowding check or verifier run yet. The CI evaluator's Laplacian agrees with finite differences to about 4e-6 relative (h = 1e-3).

**Why it worked or failed, if known:** Not measured.

**Worth retrying under other conditions?** Yes: CI x Jastrow, then verifier v1.14.3.

**Does it replace anything?** No.

## Checkpoint 2 (2026-12-24 06:20 ET, Hubbard)

**What I tried:** Wrote a JAX float64 Slater-Jastrow-backflow state for 7 polarized electrons (`research/x-sc7-3d-records/w/pol7.py` on the branch): like-spin pair Jastrow with cusp term (rs/4) R exp(-R^2) plus Gaussians, density shells, capped three-electron field, like-spin backflow, single closed-shell determinant or a plane-wave CI expansion with optimizable coefficients. Local energy by autodiff. Trained at rs 10 with a checkpointed Metropolis + Newton/SR optimizer (`w/train.py`), three-electron terms frozen.

**Result:** No energy below the listed values. Checks: Laplacian agrees with finite differences to about 6e-6 absolute, gradient to 5e-7; the plane-wave determinant alone has the exact kinetic energy 17793.38 uHa/e; 256 evaluations take 0.81 s on one thread. The rs 10 training start (Slater plus bare cusp term) samples at about +30,227 +- 1,469 uHa/e (listed -53,143.6), and over 5 rounds the energy rose: +29,035 +- 2,934, +34,745 +- 2,724, +83,765 +- 2,276, +67,041 +- 2,303 uHa/e. No R-hat, crowding or verifier run.

**Why it failed:** The bare cusp term is a large positive bump at rs 10 (about 1 per pair, peak near 0.66 rs), so the start is a poor state; the optimizer steps were far too large (step measure q about 95-180), and the pair coefficients grew to order 10. Acceptance alternated between about 0.5 and 0.

**Next:** Start from a Jastrow whose Gaussian part cancels the long-range bump of the cusp term, use much smaller steps (CAP about 0.02, larger damping), then add backflow, three-electron terms and CI coefficients. Commit 70ad37584a835382d3d0df9891453aed1a56c2fd on hubbard-x-sc7-3d-records-20261224.
