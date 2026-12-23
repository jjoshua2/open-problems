---
title: Estimation of non-normalized statistical models by score matching
authors: A. Hyvarinen
year: 2005
link: https://www.jmlr.org/papers/v6/hyvarinen05a.html
code: none given
code_licence:
models: HEG2D
systems: statistics, no physical system
energy_kind: none
comparable: no, it is a method paper with no electron-gas energies
read: abstract
experiments: V-047, F-050
entries:
added: 2026-12-23, Claude
---

**Main result:** Fits a density known only up to its normalization by matching the gradient of its logarithm to that of the data. The unknown data gradient drops out after integration by parts, so only first and second derivatives of the model are needed.

**What we use it for:** The same integration by parts projects the drift of our state on six fixed vector fields in [HEG2D-balance](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-balance/README.md#L50). See [imaginary-time-local-flow](../formulas/imaginary-time-local-flow.md).

**Watch out for:** We use the identity, not the estimation method. With $p=\Psi^2$ the score is $2\nabla\log\Psi$, which is where the factor one half in our formula comes from.
