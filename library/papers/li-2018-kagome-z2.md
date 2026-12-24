---
title: Z2 spin liquid ground state of the spin-1/2 Kagome antiferromagnetic Heisenberg model
authors: T. Li
year: 2018
link: https://arxiv.org/abs/1807.09463
code: none given
code_licence: unknown
models: Heisenberg
systems: kagome, periodic, L x L x 3 sites, fitted up to L = 18 (972 sites)
energy_kind: variational
comparable: yes; the 972-site listed value has this kind of state behind it, as quoted in arXiv 2611.05174
read: part
experiments: Q-18
entries:
added: 2026-12-24, Claude
---

**Main result:** adding pairing up to third neighbours to the kagome Dirac state, six numbers in all, lowers the energy a little at every size, and the difference survives at large size. Sun et al. (arXiv 2611.05174) quote -0.428899(1), -0.428783(1), -0.428753(1) and -0.428737(1) at 108, 192, 300 and 972 sites.

**What we use it for:** it closes a question: better mean-field parameters are worth about 0.00002 per site at 972 sites, against 0.0035 from our factor. Fluxes and pairing are not where kagome energy is left.

**Watch out for:** the paper calls the state gapped; neural states of 2026 favour the gapless one. Pairing mixes in states that the Lanczos step handles badly: Becca et al. (arXiv 1412.2656) find that at 192 sites the plain Dirac state extrapolates lower than a paired one. Keep the plain state under our factor.

**Energies against the listed ones:** 

| Cell | This kind of state | Listed | Ours with the factor |
|---|---:|---:|---:|
| kagome 972 | -0.428737(1) | -0.428737 | -0.43218(11) |

**On our CPUs:** six numbers, but a state with pairing needs one determinant of N/2 pairs in place of two smaller ones. Affordable, not worth it.

**Read:** the state, optimisation and energy sections; numbers for each size are in a figure.
