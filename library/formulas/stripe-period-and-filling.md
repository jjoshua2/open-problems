---
title: Stripe period, filling and spin period, with the profile of our 8x48 state
origin: standard
source: xu-2022
models: Hubbard, tJ
status: checked
checked_how: Claude 2026-12-23: profile computed from the orbitals in PR 138's checkpoint, and the relation compared with section III of Xu 2022
code: hubbard-stripe-host-state
experiments: E-130
added: 2026-12-23, Claude
---

$$
\lambda_c=\frac{\nu}{\delta},\qquad \lambda_s=2\lambda_c
$$

**Symbols:** $\delta$ hole doping per site, $\nu$ holes per unit length of one domain wall ($\nu=1$ filled, $1/2$ half filled), $\lambda_c$ charge period, $\lambda_s$ period of the staggered spin (it changes sign at every wall).

**Holds when:** vertical, site- or bond-centred stripes that carry all the holes. The cell length must be a multiple of $\lambda_s$, not just of $\lambda_c$, to fit periodic boundaries.

**8x48 at $\delta=1/12$:** $\lambda_c=12$ filled, 8 for two thirds, 6 for half filled. $\lambda_s=24$, 16, 12, all of which fit 48.

**Our state (PR 138), from its orbitals before projection:** four walls 12 sites apart, density 0.71 at the wall and 0.996 between walls, staggered $S^z$ up to 0.41 with a sign change at each wall, uniform across the 8 direction. That is the **filled** stripe. "Period-24" in its name is the spin period.

**Not recorded:** the mean-field Hamiltonian that produced these orbitals. The branch holds the orbitals only, so they can't be regenerated from what was pushed.
