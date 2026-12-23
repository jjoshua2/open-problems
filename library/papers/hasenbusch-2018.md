---
title: Exploiting the hopping parameter expansion in the hybrid Monte Carlo simulation of lattice QCD with two degenerate flavours of Wilson fermions
authors: M. Hasenbusch
year: 2018
link: https://arxiv.org/abs/1805.03560
code: none given
code_licence:
models: HEG2D
systems: lattice QCD, two Wilson flavours
energy_kind: none
comparable: no, it is a method paper with no electron-gas energies
read: part
experiments: E-166
entries:
added: 2026-12-23, Claude
---

**Main result:** Takes the leading powers of the hopping matrix out of the fermion determinant exactly, through their traces, and leaves only the remainder to the noisy estimate (Eqs. 24 and 25). On the smaller lattice this made the simulation two to three times faster.

**What we use it for:** Precedent for removing the trace before estimating the Jacobian noisily in [VOLUME.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/VOLUME.md#L120). Our step $C=T\,e^{I-T}$ is the lowest order of the same idea. See [flow-volume-local-blocks](../formulas/flow-volume-local-blocks.md).

**Watch out for:** The paper does not reweight. It corrects the filtering with an accept or reject step inside hybrid Monte Carlo.
