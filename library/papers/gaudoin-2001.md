---
title: Inhomogeneous random-phase approximation and many-electron trial wave functions
authors: R. Gaudoin, M. Nekovee, W. M. C. Foulkes, R. J. Needs, G. Rajagopal
year: 2001
link: https://doi.org/10.1103/PhysRevB.63.115115
code: none given
code_licence:
models: HEG3D
systems: 122 electrons at rs 2 in 3D; also a 64-electron gas in a cosine potential
energy_kind: variational
comparable: no, one 3D density with an RPA Jastrow and no backflow, used as a test of the trial form
read: part
experiments: F-085, V-064
entries:
added: 2026-12-23, Claude
---

**Main result:** Derives a Slater-Jastrow trial state from the random-phase approximation. The plasmon part of the Hamiltonian is a set of oscillators, so its ground state is a Gaussian in the density modes, and that Gaussian is the Jastrow factor (Eq. 3.11, uniform case). In the uniform 3D gas the long-range pair function is $-1/(\omega_p r)$, and a factor $1-e^{-r/F}$ restores a cusp (Eq. 2.12). The new part is the extension to an uneven density.

**What we use it for:** [STAR.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/STAR.md#L103) cites it as physical background for replacing charge shells by a Gaussian band. Nothing is taken from it: no constant or formula in our code comes from this paper.

**Watch out for:** Everything in it is three-dimensional ($4\pi/k^2$, $\omega_p=\sqrt{4\pi n}$). STAR.md is about 2D cells and does not say so. For the 2D kernel use [krotscheck-2020](krotscheck-2020.md) with $v(k)=2\pi/k$. The sign convention is $\Psi=D\,e^{+J}$ with $J=\tfrac12\sum_{ij}u$, the same sign as our log amplitude and opposite to many papers. I read the arXiv version (cond-mat/0005305), which has the older title "Many-Electron Trial Wave Functions for Inhomogeneous Solids". The journal page refused to load.
