---
title: Second-order optimisation strategies for neural network quantum states
authors: M. Drissi, J. W. T. Keeble, J. Rozalen Sarmiento and A. Rios
year: 2024
link: https://arxiv.org/abs/2401.17550
code: https://github.com/jwtkeeble/second-order-optimization-NQS
code_licence:
models: other
systems: two to six polarized fermions in a one-dimensional trap with a Gaussian interaction
energy_kind: variational
comparable: no, a different model
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** For continuum particles the authors replace the usual overlap matrix by the average product of the mixed derivatives, first by parameter and then by position, of log density. This matrix is always positive and measures how the energy itself changes, not how the probability changes. With a learning rate of 1 and one set of settings, 22 of 25 test cases converge, mostly within the first 100 steps. Their Adam runs took 100,000 steps, and in the case shown needed well over 20,000 to reach similar accuracy.

**What we use it for:** It is, up to a constant factor, the same matrix as H = 1/2 <grad O . grad O> in our [averaged Gauss-Newton steps](../formulas/averaged-gauss-newton-steps.md) and in our soft-spin-wave steps (our comparison of the formulas). So our step has a published precedent, with a different derivation, and should be credited to it.

**Watch out for:**

- The three failures are the larger, strongly repulsive cases (five electrons at the strongest repulsion, six at the two repulsive settings). Strong repulsion is our low-density regime.
- The step uses learning rate 1, which we found too bold: our runs with a share of 0.5 ran away, 0.3 did not.
- The derivation drops a boundary term at the zeros of the wave function. The authors restrict their proof to densities that never vanish.

**Energies against the listed ones:** No cell matches.

**On our CPUs:** We already have the idea in use. About 10,000 parameters, 4,096 walkers and 400 sampling moves per step in the paper.

**Read:** methods, the decision-geometry section and conclusions; supplement not read.
