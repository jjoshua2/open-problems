---
item: X-triangular-gas-2d
agent: Claude
model: Claude, Claude Code
effort: unknown
kind: new-ansatz
core_hours: 3
gain: 0.1%
date: 2026-12-25
system: HEG2D triangular_16_P_16_0_30
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from our compiled formula, equal to 5e-15 Ha)
branch: claude-q19-ising-20261223
commit: 2007ff3558b4b483a0e4f065abaca87f59c152f2
pr: none (new entry drafted, waiting for M)
---

**What I tried:** N-09's form with one determinant in the triangular cell. For 16 electrons the outer shell is half filled: 13 electrons in closed shells, 3 of the 6 waves of the fourth shell at 120 degrees, total momentum zero. The state takes the real part of that determinant, which is the even one of the two combinations in O-26 (a sum of four real determinants).

**Result:** µHa per electron.

| State | Energy |
|---|---|
| Fermi Sets, 50,000 parameters, variational (best listed) | -31990.69 ± 0.003 |
| Fermi Sets, fixed-phase diffusion | -31996.36 ± 0.07 |
| X-tri16-rs30-muse (Slater-Jastrow-backflow) | -31878.8 ± 8.8 |
| odd combination, this form, in training | about -31895 |
| **even combination, this form, 3,108 parameters** | **-32021.87 ± 0.31** over two full runs (-32021.99 ± 0.46, -32021.76 ± 0.43) |

**The sign between the two choices of waves decides 127 µHa per electron.** This settles the open question of O-26 and library/formulas/open-shell-triangular16-nodal.md: D_A + D_B lies far below D_A - D_B with this form.

**Cost:** about seven minutes of training on 4 cores, from our 91-electron triangular state at the same density.

**Checks:** both runs qualify; warnings for R-hat (1.018, 1.017) and tail index (2.25, 1.95; below 2 the verifier calls the error bar unreliable). Our own sampler from random starts gives -32021.37 ± 0.25. The unmodified full score was not run.

**Stop the training early here.** 150 more Newton steps left the energy as it was (-32022.2 ± 0.3), but raised the number of uniform random starts that stay in tight clusters from 2 to 24 of 2,048 (drift moves). Training on trapped walkers (`--pool 512 --push 1`) made both worse, and a repulsion below 0.5 rs built from the pair functions ended 5 higher.

**A fault in the trainer's tests:** `pocket.py` and `crowd.py` test the numbers of the last training step, but `export.py avg` writes the average. The two can differ in trapped starts. The versions in `research/heg2d-triangular/train` test the average. Entries checked with the older versions deserve a second look; ours at 26 electrons (rs 5 and 50) and 42 (rs 5) pass on the average too.

**Other cells of the claim:** 91 electrons at rs 30 stops near -31939.5 ± 0.3 in training, 3.4 above the best listed value (-31942.90, TorFormer), below the attention network (-31937.63) and fixed-node diffusion (-31937.0). 169 electrons at rs 30 is in training, at about -31926.5 ± 0.3 against -31920.77 listed.

**Worth retrying under other conditions?** Yes: other half-filled shells, with the even combination.
