---
title: Optimum and efficient sampling for variational quantum Monte Carlo
authors: J. R. Trail, R. Maezono
year: 2010
link: https://doi.org/10.1063/1.3488651
code: none given
code_licence:
models: HEG2D
systems: Li, C, O and Ne atoms and small molecules
energy_kind: variational
comparable: no, it is a method paper with no electron-gas energies
read: part
experiments: E-167, E-168
entries:
added: 2026-12-23, Claude
---

**Main result:** Samples need not follow $\psi^2$. Eq. 13 gives the error of the weighted energy for any sampling density and Eq. 20 the density that makes it smallest. A cheap density built from two determinants with different nodes (Eq. 28) raises the error by 29% at a fixed number of samples but is far cheaper, so it wins at fixed computing time. Away from $\psi^2$ sampling the infinite variance of gradient estimates at the nodes also goes away.

**What we use it for:** Background for the sampling guides in [ARC.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/ARC.md#L156), which cites it correctly for sampling a density other than the trial. The guides themselves are ours. See [guided-sampling-variance](../formulas/guided-sampling-variance.md).

**Watch out for:** The paper warns that with $\psi^2$ sampling most estimates used in optimization, other than the energy, have tails like $x^{-5/2}$ and no variance. That applies to our node-moving steps (E-152, and any backflow gradient), whose error bars assume a finite variance. An earlier paper by Trail alone (arXiv 0909.5504) has the residual sampling version. Read in the arXiv version, 1011.4344.
