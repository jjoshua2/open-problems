---
title: Variance reduction for forces and pressure in variational Monte Carlo
authors: David Linteau, Saverio Moroni, Giuseppe Carleo, Markus Holzmann
year: 2026
link: https://arxiv.org/abs/2603.14521
code: none noted
code_licence: 
models: hydrogen, electronic structure
systems: 128 hydrogen atoms at rs = 1.19
energy_kind: variational
comparable: no, forces and pressure of hydrogen
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** Three cheap ways to cut the noise of Monte Carlo averages. First, use the rejected moves: replace O at the current point by a*O(proposal) + (1-a)*O(old point), where a is the acceptance probability. This has no bias. Second, average over several proposals, more of them near a node. Third, cut off or smooth the divergence at nodes, with a bias that falls as the square of the cutoff. For 128 atoms the variance falls by 1.24e5 with the covariance form alone, 1.30e5 with acceptance weights added, 1.76e5 with the node treatment added, and 1.95e5 with ten proposals.

**What we use it for:** The paper says the estimators also apply to energy gradients. The likely use for us is the optimiser step of states with nodes (Hubbard, electron gas), where the product of two diverging factors sets the noise.

**Watch out for:** Almost all of the large factor comes from the covariance form, which our optimisers already use for gradients. What is new for us is the last factor of about 1.4 to 1.6. The acceptance form also needs the local energy at the proposals, which for a lattice determinant state costs as much as a new sample. It does not lower the energy of a finished state.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** no training cost is involved. Usable as one idea; worth it only where the node part of the gradient noise is shown to dominate.

**Read:** main text and the estimator derivations.
