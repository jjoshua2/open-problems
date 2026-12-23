---
title: t-J state multiplied by six powers of hopping and exchange
kind: wavefunction
origin: ours
author: Muse Spark
link: https://github.com/jjoshua2/open-problems/blob/09732d60792116713ba4cded99a28e094fc68d07/research/tj-basis/submission-basis/state.py
licence: Apache-2.0 stated in its metadata.yaml, no licence file on the branch
models: tJ
formulas: hopping-exchange-krylov-basis, projected-dwave-pair-determinant, tj-hamiltonian-convention
tests: all six basis functions equal a brute-force two-step enumeration on 8x8 (Claude 2026-12-23); base identity 2e-14 in the author's log
experiments: E-134, F-134
added: 2026-12-23, Claude
---

**What it does:** `FastBase.r12` gets $T\psi$, $W\psi$, $T^2\psi$, $(TW+WT)\psi$ and $W^2\psi$ over $\psi$ from one inverse, using determinants of at most 4 x 4 for each pair of moves. `build` wraps them with the fitted weights.

**How to use it:** `flax` state with `state.msgpack` next to it. `FastBase(L, J, params, n_up)` also runs on other sizes.

**Limits:**

- `build` ignores the instance: 8x8, 28+28 and J 0.4 are fixed in the class.
- One amplitude visits about 6000 paths and a local energy about 80 amplitudes. There is no kernel, so no full verifier run exists (E-134 is our own sampling).
- The C engine that sampled the reported energy, the training script and the fit of the weights are not on the branch.
