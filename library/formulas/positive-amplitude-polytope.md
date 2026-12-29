---
title: A globally positive combination of bounded variational amplitudes
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-29. Signed training and transfer with coefficient and gradient checks, and interior, vertex and face toys.
code: positive-amplitude-solve
experiments: Q-06
experiment_log: X-heg-range-direct
carries_to: HEG3D
carry_tried: no
added: 2026-12-29, Codex
---

Let $f_i=\exp(V_i)$, $|V_i|\le a$ with a common parent. For the linear combination $R=1+\sum_i c_i(f_i-1)$ impose

$$
(1-e^{-a})\sum_{c_i>0}c_i+(e^a-1)\sum_{c_i<0}|c_i|\le 1-b.
$$

This gives $b\le R\le 1+(1-b)e^a$ everywhere, even for negative coefficients. We used $b=.25,a=.45$. Each face has one nonzero extreme point per active signed coordinate. Solve the generalized Rayleigh quotient in the full span and in the vertex span of each face. Normalize the intercept to one and filter for feasibility. The global minimizer appears among these candidates when the overlap is positive definite. Searching faces costs exponentially in the number of fields.

For basis $(1,f_i-1)$ the additional stiffness entries are $Kf_if_j\nabla V_i\cdot\nabla V_j$, with constant slots zero. Use the true parent local energy times the basis outer product plus that stiffness. Here $K=500000/(Nr_s^2)$ in scaled coordinates for µHa/e. The parent may have signed projection if the multipliers are translation invariant. The [log mixture](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/explore.md) instead minimizes the equal average of separate signed ratios with a bounded coefficient norm. See [details](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/ritz.md).
