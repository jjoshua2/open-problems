---
title: Accepted Slater-Jastrow-backflow entries for the 2D and 3D electron gas (qmbl-heg2d)
authors: patunz, with Claude Code
year: 2026
link: https://github.com/quantum-many-body-leaderboard/open-problems/pull/7
code: https://github.com/patunz/qmbl-heg2d/tree/7ea9812f993ef36a26f9329a588ad6525f91a86e
code_licence: Apache-2.0
models: HEG2D, HEG3D
systems: 2D square, 18 cells: N 21 26 37 42 at rs 1 to 40; 3D simple cubic, 27 cells: N 14 38 54 at rs 0.1 to 90; all Gamma
energy_kind: variational
comparable: yes: official rows, measured twice by the leaderboard verifier
read: full
experiments: V-023, V-067, V-068, V-069, V-070, V-071, E-092, E-093, E-094, E-096, E-112
entries: 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 65, 93, 130, 142
added: 2026-12-23, Claude
---

**Main result:** A 36-parameter state optimised by stochastic reconfiguration, accepted for 45 cells. It has a two-spin polynomial pair term, four shells of plane-wave Jastrow, two-spin polynomial backflow cut at half the cell, and one plane-wave determinant per spin.

**What we use it for:** Base state for nearly all our electron-gas entries, and the official bar for the PRs listed above. Other PRs start from its parameters in cells where the bar is a different paper.

**Watch out for:**

- **The equal-spin cusp is not right.** The pair term has the correct slope (1/3 in 2D, 1/4 in 3D), but the equal-spin backflow function has a free linear term. Near contact the determinant then adds an extra slope $2\eta'(0)/(1+2\eta(0))$ to log psi. [lopez-rios-2006](lopez-rios-2006.md) removes it by setting $\eta'(0)=0$. In `state.py` no such constraint exists ([poly_cut and the backflow line](https://github.com/patunz/qmbl-heg2d/blob/7ea9812f993ef36a26f9329a588ad6525f91a86e/state.py#L101-L135)).
- **Size of the effect,** from all 44 files in `checkpoints/`: in 2D the extra slope is between -0.035 and +0.030 (up to 11% of 1/3). In 3D it is -0.02 to -0.08 at rs 30 and beyond, but **larger than the correct slope at many higher densities**: -0.55 at rs 4 and -2.6 at rs 0.1 for 14 electrons, against 0.25.
- We confirmed it numerically by bringing two equal-spin electrons together. Total slope: 0.296 for 37 electrons at rs 10 (expected 0.298), -0.32 for 14 at rs 4 (expected -0.30) and 0.173 for 14 at rs 30 (expected 0.175).
- The energies stay valid upper bounds. The local energy has a $1/r$ spike at equal-spin contact, which the antisymmetric zero makes rare. It costs variance and a little energy, mostly in 3D at high density. States that copy these backflow parameters inherit it.
- The backflow and pair terms stop at half the cell, so long waves rest on four plane-wave shells only.
- The leaderboard keeps the submitted error bars. They come from the author's own long runs and are 3 to 40 times smaller than those of our entries.
- A different accepted submission by the same account is `patunz-2026-j1j2`.
