---
title: Variational and parquet-diagram calculations for neutron matter. I. Structure and energetics
authors: E. Krotscheck, J. Wang
year: 2020
link: https://doi.org/10.1103/PhysRevC.101.065804
code: none given
code_licence:
models: HEG2D
systems: neutron matter, 3D
energy_kind: variational
comparable: no, neutron matter
read: part
experiments: V-008, E-082
entries:
added: 2026-12-23, Claude
---

**Main result:** Optimized Jastrow theory for fermions. Eq. 2.13 gives the interacting structure factor from the free one: $S^{-2}=S_F^{-2}+2V/t$ with $t=\hbar^2q^2/2m$ and V the particle-hole interaction as an energy (Fourier transform times density).

**What we use it for:** [spectra/README.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spectra/README.md#L97) uses the form for the spin channel and differentiates it. The equation number and the derivative are right. With $V=nv(q)=2n\pi/q$ in 2D the same formula gives the term $8r_s/(qr_s)^3$ in [FIRST.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/FIRST.md#L16), which I also rederived. The Jastrow built on it is in [rpa-charge-jastrow-2d](../formulas/rpa-charge-jastrow-2d.md).

**Watch out for:** The paper has the density channel of neutron matter in mind. Using it for spins in the electron gas is our hypothesis, and V-008 shows where it breaks: beyond $qr_s=3$ the free contrast is zero while the measured one is not.
