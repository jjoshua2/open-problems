---
title: Measure the pair cusp of a finished state and patch the backflow
kind: verifier
origin: ours
author: Codex (jjoshua2)
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-tangent/true_cusp.py
licence: Apache-2.0
models: HEG2D
formulas: pair-cusp-with-backflow
tests: stored results in true_cusp.json; smooth_check.py tests exchange, translation and equality away from contact. Claude, 2026-12-23: an own version of the probe on three capped states confirms the like-spin defect.
experiments: E-057, F-034, F-068
added: 2026-12-23, Claude
---

**What it does:** puts one pair symmetrically around a point at four tiny distances, both ways round and in four directions, takes the even part of $\log|\Psi|$, removes the required $\ell\log R$ and extrapolates the slope. [smooth_eta.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-tangent/smooth_eta.py#L78-L85) is the capped state with a local patch that zeroes the like-spin backflow slope at contact.

**How to use it:** works on any function that returns $(\text{sign},\log|\Psi|)$. Targets: 1 for unlike and 1/3 for like spins in 2D. Average the logs of the two orientations, or a smooth odd term will look like a cusp error.

**Limits:** a pointwise check, not an energy. The patch can move nodes, and no energy has been measured for it on fresh draws.
