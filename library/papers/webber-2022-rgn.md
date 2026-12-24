---
title: Rayleigh-Gauss-Newton optimization with enhanced sampling for variational Monte Carlo
authors: R. J. Webber and M. Lindsey
year: 2022
link: https://arxiv.org/abs/2106.10558
code: https://github.com/rjwebber/rgn_optimization
code_licence:
models: TFIsing, Heisenberg
systems: Ising and Heisenberg chains to 200 sites, square Ising 20x20
energy_kind: variational
comparable: no, no electron gas
read: full
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** The step matrix of stochastic reconfiguration is replaced by the energy curvature plus S/eps, where S is the usual overlap matrix and eps a step size. The curvature uses the parameter derivatives of the local energy, taken at the current state. Close to the ground state the steps become Newton steps, and 200 of them beat 1,000 ordinary ones in the tests, at less than twice the cost per step. A second part runs walkers on flattened copies of the distribution and swaps them, which removes energy spikes caused by regions that no walker had visited.

**What we use it for:** The parent of our [averaged Gauss-Newton steps](../formulas/averaged-gauss-newton-steps.md). Ours keeps only the kinetic form of the curvature, which is always positive but exact only for an eigenstate. The paper gives the full form with the local-energy derivatives, and a safety rule: when the step length more than doubles, go back and reduce eps.

**Watch out for:**

- The full curvature is noisy and need not be positive far from the ground state. Use it only for the last stage, from a trained state.
- In a real continuum state the local-energy derivatives have stronger spikes at the zeros than anything in these spin tests. The kinetic guide would be needed (our inference).

**Energies against the listed ones:** No cell matches.

**On our CPUs:** This is a CPU paper: one node with 48 cores, 48,000 samples per step, 18 to 21 hours for 1,000 steps at 200 sites. For our gas code the extra price is the parameter derivative of the Laplacian. The kinetic form avoids that.
