---
title: Finite-size error in many-body simulations with long-range interactions
authors: S. Chiesa, D. M. Ceperley, R. M. Martin and M. Holzmann
year: 2006
link: https://doi.org/10.1103/PhysRevLett.97.076404
code: none given
code_licence:
models: HEG3D, silicon
systems: 3D gas at rs 10 with N 12 to 54, diamond silicon
energy_kind: extrapolated
comparable: no: size corrections toward infinity
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** Most of the 3D size error comes from the missing small wavevectors of the structure factor and the pair Jastrow term. The leading correction is $\hbar\omega_p/(2N)$ per electron, shared equally by kinetic and potential energy. Read through a web reader on arXiv cond-mat/0605004.

**What we use it for:** Motivation for treating long and short waves separately.

**Watch out for:**

- 3D only. In 2D the leading power is $N^{-5/4}$: see [drummond-2008](drummond-2008.md).
- The equal split between kinetic and potential energy also holds in 2D by our own check, which is how we found the slip noted there.
