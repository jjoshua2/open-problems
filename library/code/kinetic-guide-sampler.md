---
title: Sampler that visits nodes more often
kind: sampler
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/guide_transfer.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: kinetic-guide-distribution
tests: kinetic identity balances under the guide where the ordinary run flagged it (E-173); source compares two seeds; unbiasedness and variance formula checked on a toy (Claude 2026-12-23)
experiments: E-173, E-171, F-031
added: 2026-12-23, Claude
---

**What it does:** builds a C++ sampler for $|\psi|^2(c+T_g)$ by patching the ordinary one, and returns energies with the weights $1/(c+T_g)$. First version for squares: [spinfit/guide.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinfit/guide.py). Reweighted comparisons on its samples: [spinfit/weighted.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinfit/weighted.py).

**How to use it:** run a short ordinary pilot, take the mean gradient-squared kinetic energy as `mu`, use `c = 0.2*mu`. Then `sample_guide(id, tag, seed, spec)`. Every average needs the weight: `(w*A).mean()/w.mean()`.

**Limits:** it edits C++ source text by string replacement, so it breaks if `gas.cpp` style changes. It needs the banks and libraries of the earlier studies. For new work copy the four changes: drift damping, ratio term, reverse drift, weight.
