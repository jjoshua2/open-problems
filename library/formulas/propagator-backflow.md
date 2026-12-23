---
title: Propagator backflow amplitude
origin: paper
source: liu-zhang-propagator-backflow-2026
models: Hubbard
status: unchecked
checked_how: transcribed from Eqs. 6 and 7 of the paper by Claude, 2026-12-23; not derived or run
code: 
experiments: Q-11
carries_to: HEG2D, HEG3D
carry_tried: partly
added: 2026-12-23, Claude
---

$$
\Psi(x) = J(x)\,\langle x|\,e^{-\tau K/2}\,e^{-\hat V[x]}\,e^{-\tau K/2}\,|\Phi_0\rangle,
\qquad \hat V[x]=\sum_{i\sigma}V_{i\sigma}(x)\,\hat n_{i\sigma},
\qquad V_{i\sigma}=\left.\frac{\partial \Gamma_i}{\partial n_{i\sigma}}\right|_{n=n^x}
$$

$$
\Gamma_i = u\,n_{i\uparrow}n_{i\downarrow} + \sum_{j\in\mathcal N_i}\left(v^c_{ij}\,n_i n_j + v^s_{ij}\,s_i s_j\right) + g_i
$$

**Symbols:** x is the electron configuration, with occupations 0 or 1. K is the nearest-neighbour hopping operator with its minus sign. J is a charge and spin Jastrow factor. Phi0 is a mean-field state: a Slater determinant or a paired state. tau and u are free parameters; tau U equals u only in the short-time limit. n_i is the charge and s_i the spin (up minus down) on site i. N_i is the set of sites in the first few neighbour shells. The couplings v depend only on the shell. g_i is the output of a small one-layer tanh network shared by all sites.

**Holds when:** it is an ansatz, so any parameters give an upper bound. The "onsite" level keeps only the u term, "quadratic" adds v, and the network levels add g.

**In the code:** none yet. Each amplitude is one determinant, and one hop changes a number of rows and fields that depends on the range, not on the lattice size.

**Other problems** (partly tested): the electron-gas relative is [our imaginary-time displacement](imaginary-time-displacement-amplitude.md): both take the move and its price from one short imaginary-time step.
