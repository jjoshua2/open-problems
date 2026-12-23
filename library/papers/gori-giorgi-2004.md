---
title: Pair-distribution functions of the two-dimensional electron gas
authors: P. Gori-Giorgi, S. Moroni and G. B. Bachelet
year: 2004
link: https://doi.org/10.1103/PhysRevB.70.115102
code: on request from the authors (Fortran), not published
code_licence:
models: HEG2D
systems: N 42, 50, 50 and 45 for polarization 0, 0.48, 0.80 and 1; analytic fits over density and polarization
energy_kind: none
comparable: no: structure, not energies
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** Analytic fits for the total pair distribution at any polarization and for the spin-resolved one of the unpolarized gas, based on fixed-node reptation runs. Backflow nodes change the pair distribution very little. Read from arXiv cond-mat/0403050.

**What we use it for:** Exact constraints for spin-resolved correlations. Eqs. (3) to (5) give the contact conditions. Eq. (8) gives the long-wave structure factor, which does not depend on polarization.

**Watch out for:**

- **Units of q.** In Eq. (8), $S\to q^{3/2}/(2^{3/4}r_s^{1/2})$ with $q=k/k_F$ and $k_F=\sqrt{2}/r_s$, the unpolarized value at every polarization. In inverse bohr the same law is $S\to r_s k^{3/2}/2^{3/2}$. We checked both against the 2D plasmon energy. Mixing them causes the slip described in [drummond-2008](drummond-2008.md).
- The authors estimate size effects of order 0.01 in the pair distribution.
- Our notes use no fitted parameters from this paper.
