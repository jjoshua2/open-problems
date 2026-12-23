---
title: One flavor mass reweighting in lattice QCD
authors: J. Finkenrath, F. Knechtli, B. Leder
year: 2013
link: https://arxiv.org/abs/1306.3962
code: none given
code_licence:
models: HEG2D
systems: lattice QCD
energy_kind: none
comparable: no, it is a method paper with no electron-gas energies
read: part
experiments: E-166
entries:
added: 2026-12-23, Claude
---

**Main result:** Estimates a ratio of determinants with Gaussian random vectors (Eq. 7) and gives the exact variance of that estimate (Eqs. 9 and 10). The variance is finite only if all eigenvalues of $A+A^\dagger$ exceed 1 (Eq. 11). Splitting the ratio into small steps keeps the noise under control.

**What we use it for:** Precedent for the random-probe Jacobian in [VOLUME.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/VOLUME.md#L120). See [flow-volume-local-blocks](../formulas/flow-volume-local-blocks.md). The citation is fair.

**Watch out for:** The paper uses complex vectors and estimates an inverse determinant. We use real vectors and estimate the determinant itself, so its Eq. 9 becomes a square root and its A is our $C^{-2}$. Do not copy the variance formula without that change.
