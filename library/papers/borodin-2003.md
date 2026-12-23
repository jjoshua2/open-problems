---
title: Janossy densities I. Determinantal ensembles
authors: A. Borodin, A. Soshnikov
year: 2003
link: https://arxiv.org/abs/math-ph/0212063
code: none given
code_licence:
models: HEG2D
systems: determinantal point processes
energy_kind: none
comparable: no, it is a method paper with no electron-gas energies
read: part
experiments: E-023
entries:
added: 2026-12-23, Claude
---

**Main result:** For points distributed with determinantal correlations and kernel K, the density for having exactly the points $x_1..x_k$ in a region I is $\det(1-K_I)\det[L_I(x_i,x_j)]$ with $L_I=K_I(1-K_I)^{-1}$ (Eqs. 6 and 7).

**What we use it for:** The free-fermion control for local spin order in [order/README.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/order/README.md#L92). With K built from occupied plane waves U, $L_I=U(I-B)^{-1}U^\dagger$, where B holds the overlaps inside the disk. [exchange.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/order/exchange.py#L5-L28) computes this. I tested the identity by enumerating a small discrete example, and the two forms agree to $10^{-14}$.

**Watch out for:** The note links a file, jsp2003-1.pdf, on an author page that has no readable text, so I could not confirm that it is this paper and not part II on pfaffians (arXiv math-ph/0301003). Part I holds the identity we use. The weights are for a free Fermi sea, so the control removes exchange only.
