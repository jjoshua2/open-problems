---
title: (Imaginary-)time dependent variational Monte Carlo in continuous space, lecture notes
authors: M. Holzmann
year: 2020
link: https://vaqum2020.sciencesconf.org/data/pages/Holzmann_2.pdf
code: none given
code_licence:
models: HEG2D
systems: continuous-space quantum fluids
energy_kind: none
comparable: no, it is a method paper with no electron-gas energies
read: part
experiments: E-044, E-100, F-049
entries:
added: 2026-12-23, Claude
---

**Main result:** Applies a short imaginary time to a Jastrow state and does the integral by completing the square (Eqs. 42 to 49). The result is a Jastrow state on shifted coordinates, $Q=R-\nabla U(Q)/(2\lambda)$, times $\exp(-\tau V+(\nabla U)^2/4\lambda)$. This is one way to see why backflow and a squared-gradient term appear together.

**What we use it for:** [HEG2D-laws](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-laws/README.md#L28) uses it to place our displacement and squared-displacement terms. The equation range is right.

**Watch out for:** Here the squared gradient enters the log amplitude with a **plus** sign. In our amplitude the squared displacement has a **minus** sign, because we evaluate the free kernel at one displacement and do not integrate over it. The note explains this. Do not copy the coefficient from one form to the other. The year is that of the VAQUM 2020 school.
