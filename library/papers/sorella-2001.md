---
title: Generalized Lanczos algorithm for variational quantum Monte Carlo
authors: S. Sorella
year: 2001
link: https://doi.org/10.1103/PhysRevB.64.024512 (read as https://arxiv.org/abs/cond-mat/0009149)
code: none given
code_licence:
models: tJ
systems: periodic tilted clusters: 26 sites with 4 holes (J=0.3, 0.5, 1), 32 sites with 2 holes, 98 sites with 14 and 48 holes (J=0.4)
energy_kind: variational, projected, extrapolated, exact
comparable: partly: same Hamiltonian, but none of its clusters is one of our cells
read: part
experiments: E-134, E-133
entries:
added: 2026-12-23, Claude
---

**Main result:** a few Lanczos steps can be applied to a Monte Carlo wave function by stochastic reconfiguration, and the energy can then be extrapolated to zero variance. Table I compares plain VMC, one and two Lanczos steps, fixed node, and the optimised combination.

**What we use it for:** a yardstick for the operator-basis state in pull request 109, which contains the two-Lanczos-step state as a special case. For 14 holes on 98 sites at $J=0.4$ the table gives -0.6653 (VMC), -0.6807 (one step), -0.6865 (two steps), and -0.692(1) extrapolated. Two steps gain 0.021 per site there. Our basis gains 0.019 on the 8x8 cell, so our gain is of the expected size.

**Watch out for:**
- The 26-site, 4-hole rows have exact energies (-0.64262, -0.78812, -1.17493 for $J$ = 0.3, 0.5, 1.0). They are a cheap test for any new t-J code. The first two also appear in [lugas-2006](lugas-2006.md), whose Eq. (1) has the $-\tfrac14 n_in_j$ term, so both papers use the same Hamiltonian.
- The gain per Lanczos step shrinks with size, because one step corrects a fixed amount of energy and not a fixed amount per site.
