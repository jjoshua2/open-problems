---
title: CPU sampler and field kernels for small closed-shell gases
kind: sampler
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/gas.cpp
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: periodic-distance-and-gaussian-field, reweighted-energy-identity, paired-energy-differences
tests: bounded field against explicit triple sums and C++ gradient and Laplacian against finite differences (Claude 2026-12-23, 14/60 and 26/20); own parity file results/parity.json; no official verifier run
experiments: V-101, V-107
added: 2026-12-23, Claude
---

**What it does:** C++ energy, gradient and Laplacian of the patunz 36-parameter state plus the bounded periodic field, Ewald energy, and a Metropolis chain that mixes gradient-guided and symmetric moves. Half of the chains start compressed. Python wrappers are in [sampler.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/sampler.py), features, fits and paired scores in [theory.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/theory.py) and [field.cpp](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/field.cpp).

**How to use it:** From `research/heg-periodic-fields` in a checkout. Run `bash build.sh`, then `Gas(26, 20).draw(seed=1)`. Output columns are log amplitude, sign, Laplacian of the log, squared gradient, scaled potential, local energy in µHa per electron, acceptance, then positions in units of $r_s$. The reverse proposal is included for guided moves: [gas.cpp](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/gas.cpp#L136-L150).

**Limits:**
- Only 14, 21, 26, 37 and 42 electrons, square or cubic, zero twist. Arrays are fixed at 48 electrons.
- It reads parent weights from `../raw` and writes samples to `../banks`. `replay.sh` fetches them.
- `-march=native` changes the random path between machines.
- Several cells share seed numbers, so errors in different cells are not independent.
