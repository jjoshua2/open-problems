---
title: Fast Ewald summation for electrostatic potentials with arbitrary periodicity
authors: D. Saffar Shamshirgar, J. Bagge, A.-K. Tornberg
year: 2021
link: https://doi.org/10.1063/5.0044895
code: none given
code_licence:
models: HEG2D
systems: point charges with 0, 1, 2 or 3 periodic directions
energy_kind: none
comparable: no, it is a method paper with no electron-gas energies
read: part
experiments: E-166
entries:
added: 2026-12-23, Claude
---

**Main result:** The Fourier part of an Ewald sum is done on a grid: spread the charges with a smooth window, transform, multiply by the kernel divided by the squared window transform, transform back and gather with the same window (Eqs. 3.8 to 3.12). The error falls exponentially with the window width. A window other than a Gaussian reaches the same error with about half the support.

**What we use it for:** Precedent for the mesh in [VOLUME.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/VOLUME.md#L120). See [gaussian-mesh-fourier-sum](../formulas/gaussian-mesh-fourier-sum.md). The note cites it fairly as spectral Ewald gridding.

**Watch out for:** Our mesh uses the plain Gaussian window, which the paper finds needs about twice the support. Its charges are 3D even when only two directions are periodic, so the 1/k kernel of our 2D gas is not in the paper. Read in the arXiv version, 1712.04732. Version 1 of that has two authors, version 2 three.
