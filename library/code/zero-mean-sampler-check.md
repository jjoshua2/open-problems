---
title: Check that samples follow psi squared
kind: verifier
origin: ours
author: Devin
link: https://github.com/jjoshua2/verifier/tree/21f6b722d5a5b6e32a75700c97eacfe2af236a44
licence: Apache-2.0
models: J1J2, Heisenberg, tJ, Hubbard, TFIsing, HEG2D
formulas: zero-mean-hermiticity
tests: tests/test_zero_mean.py; right and wrong samplers on submitted states, Devin 2026-12-25
experiments: E-236
added: 2026-12-25, Devin
---

**What it does:** gives the z-score of a sum that must average to zero. On a lattice it is one line in your local-energy loop:

`c += H_xy * ratio * log(abs(ratio))`, then compare the mean of `c` with its error over independent chains.

In the continuum, `controls()` in [heg.py](https://github.com/jjoshua2/open-problems/blob/7a1332955a92594361c4f5e5cf99cc58097ed0a2/research/methods-20261225/zero-mean/heg.py) does it for density waves, from the gradient of ln|psi|.

**When to run it:** on your own sampler, before you train or quote an energy with it. That is where the wrong samplers in our logs were. The verifier has its own samplers, and there it is [pull request 15](https://github.com/quantum-many-body-leaderboard/verifier/pull/15), as a warning only.
