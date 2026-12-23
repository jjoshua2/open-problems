---
title: Signed projection of a pinned crystal onto zero momentum
kind: analysis
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lattice/translate.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: translation-projected-energy, paired-energy-differences
tests: identity checked on a toy (Claude 2026-12-23); measured gains match the Gaussian prediction (E-119); sampled energies are compared with the saved ones inside the script
experiments: E-119, E-010, E-008, E-170, V-077, V-013
added: 2026-12-23, Claude
---

**What it does:** reads samples of a pinned state, draws common shifts, evaluates the state at both ends and the middle, and returns projected energy, paired gain, weight efficiency and the fraction of negative weights. Twisted 64 and 128 electron version, reweighted to several densities: [competition/momentum.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/competition/momentum.py). 3D polarized crystal: [winding/bcc.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/bcc.py).

**How to use it:** give the lattice translations that leave the state unchanged **including its sign**. The scripts test this first. Use the primitive cell.

**Limits:** needs a normalizable overlap between shifted copies, fine up to 128 electrons here. The estimate is a ratio, so few chains mean bias.
