---
title: Gapless Nature of Spin Liquid in the S = 1/2 Kagome Heisenberg Antiferromagnet with Neural-Network Quantum States
authors: A. Raikos, A. Sinibaldi, R. Rende, G. Carleo, F. Becca, L. L. Viteritti
year: 2026
link: https://arxiv.org/abs/2611.18840
code: https://github.com/tachys-dev/kagome_vit
code_licence: unknown
models: Heisenberg
systems: kagome, periodic, L x L x 3 sites with L = 4 to 16 (48 to 768 sites), nearest-neighbour coupling
energy_kind: variational, extrapolated
comparable: yes: S.S operators, energy per site, periodic; these are the listed kagome values
read: part
experiments: Q-18
entries:
added: 2026-12-24, Claude
---

**Main result:** a transformer that reads three-site triangles as tokens gives the lowest reliable energies on kagome tori from 108 to 768 sites. Its triplet gap falls with size and extrapolates to zero, which fits the gapless Dirac spin liquid. Extrapolating the energy to zero variance gives -0.43873(12) per site for the infinite lattice.

**What we use it for:** it is the source of the listed 108- to 768-site kagome values. Three cheap ideas carry over to any state of ours. (1) Taking psi plus its complex conjugate makes the state real at no cost. (2) Projecting on even spin inversion, psi(s) + psi(-s), removes all odd-spin parts. (3) Measure the weight of the state in each point-group representation and project on the largest one only at the end, after a cheap run without it. The 768-site value never got the point-group step, so it is the weakest listed neural value (variance 0.0059 against about 0.004 for the others).

**Watch out for:** the variances are per site. The extrapolated values are not bounds. A projected Dirac state made of real orbitals is already real, and for equal up and down orbitals spin inversion adds nothing, so ideas 1 and 2 gain nothing on our plain Dirac state (our inference).

**Energies against the listed ones:** 

| Cell | Theirs | Listed | Difference |
|---|---:|---:|---:|
| kagome 108 | -0.436788(4) | -0.436788 | 0 (same entry) |
| kagome 192 | -0.436252(3) | -0.436252 | 0 |
| kagome 300 | -0.435947(3) | -0.435947 | 0 |
| kagome 432 | -0.435813(2) | -0.435813 | 0 |
| kagome 588 | -0.435749(2) | -0.435749 | 0 |
| kagome 768 | -0.435210(2) | -0.43521 | 0 |

Nothing is given at 972 sites or above. Our 972-site value, -0.43218(11), is about 0.0035 above the level these sizes suggest.

**On our CPUs:** training used 16,384 samples a step for 10,000 steps, then 300 with symmetries, with 8 layers, 12 heads and width 72. The run time isn't stated, but it was done on GPU clusters. We can't train it on 4 cores. Useful as a reference level and for the order in which symmetries are added.

**Read:** main text, end matter and supplement; reference list skipped.
