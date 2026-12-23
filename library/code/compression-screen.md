---
title: Compression screen for clustered configurations
kind: verifier
origin: ours
author: Codex (jjoshua2)
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/witness.py
licence: Apache-2.0
models: HEG2D
formulas: compression-probability-bound, capped-displacement-square
tests: bounds.py checks the stored table with NumPy only; Claude reran it on 2026-12-23 and it passes.
experiments: F-141, F-095, E-049, E-098, V-107
added: 2026-12-23, Claude
---

**What it does:** squeezes each draw toward the box centre by 15 fixed factors and reports the change of $2\log|\Psi|$ including the volume factor. Also checks that the capped state equals the original on ordinary draws. [escape.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/escape.py) runs the second test: matched chains from spread and from squeezed starts, watching the lowest density modes. [shapes.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/shapes.py) tries stripes and part clusters.

**How to use it:** run it on draws of the final state, in output coordinates, before quoting any energy. Include the log Jacobian if you probe in input coordinates.

**Limits:** a finite scan. Passing does not prove that the state is stable or that the chains are mixed. Do both tests: a run can also be stuck in the unlikely, squeezed region (F-142).
