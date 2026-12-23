---
title: Theory of finite size effects for electronic quantum Monte Carlo calculations of liquids and solids
authors: M. Holzmann, R. C. Clay, M. A. Morales, N. M. Tubman, D. M. Ceperley and C. Pierleoni
year: 2016
link: https://doi.org/10.1103/PhysRevB.94.035126
code: none given
code_licence:
models: HEG3D, hydrogen, hydrogen-helium
systems: bcc hydrogen N 16 to 1024, liquid hydrogen N 54 and 128, Hartree-Fock gas
energy_kind: extrapolated
comparable: no: size corrections toward infinity
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** Treats size errors as the difference between a sum and an integral over wavevectors and corrects them by interpolating the structure factor and the Jastrow term. The leading 3D error per electron is $\hbar\omega_p/(2N)$, half kinetic and half potential, and backflow adds $-t/(3N)$ (Eq. 40). Read through a web reader on arXiv 1603.03957, not line by line.

**What we use it for:** Background for our interpolation of long waves when a state is moved to another cell.

**Watch out for:**

- It corrects energies toward infinite size. Our transfer changes the trial state of another finite cell and adds no correction.
- Mostly 3D. The 2D remarks are brief: the plasmon energy depends on k there and the non-analytic terms matter more. For 2D constants see [drummond-2008](drummond-2008.md), including the note on its Eq. (60).
