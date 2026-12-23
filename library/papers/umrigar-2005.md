---
title: Energy and variance optimization of many-body wave functions
authors: C. J. Umrigar, C. Filippi
year: 2005
link: https://doi.org/10.1103/PhysRevLett.94.150201
code: none given
code_licence:
models: HEG2D
systems: small molecules, for example NO2
energy_kind: variational
comparable: no, it is a method paper with no electron-gas energies
read: part
experiments: V-062, V-063
entries:
added: 2026-12-23, Claude
---

**Main result:** Gives an energy Hessian estimator with far less noise (Eq. 8). Terms whose exact mean is zero are added so that the noisy parts become covariances. The authors report an efficiency gain of at least three orders of magnitude over the plain form (Eq. 7) at no extra cost. A mix of 95% energy and 5% variance gave the most efficient wavefunctions.

**What we use it for:** Background for the exact curvature in [HEG2D-mixed/THEORY.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-mixed/THEORY.md#L100) and for the cheaper kinetic metric in [REFINE26.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/REFINE26.md#L68). Both notes cite it as related work, which is right: our curvature comes from integration by parts and a quadratic energy in the coefficients, not from Eq. 8. Ours is on [amplitude-response-derivatives](../formulas/amplitude-response-derivatives.md).

**Watch out for:** Two notes give two links (arXiv cond-mat/0412634 and the journal DOI) to this one paper. Our kinetic metric leaves out the energy-weighted covariance that both Hessians contain, so it is always positive but is not the Hessian.
