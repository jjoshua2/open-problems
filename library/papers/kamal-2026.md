---
title: Comment on "Spin-1/2 Kagome Heisenberg Antiferromagnet: Machine Learning Discovery of the Spinon Pair-Density-Wave Ground State"
authors: H. Kamal, D. Kufel, D. Vu, C. R. Laumann, N. Y. Yao
year: 2026
link: https://arxiv.org/abs/2605.28861
code: none given (NetKet)
code_licence: unknown
models: Heisenberg
systems: kagome, periodic, 48 and 108 sites
energy_kind: variational
comparable: yes at 108 sites, after dividing the total energy by 108
read: full
experiments: 
entries:
added: 2026-12-24, Claude
---

**Main result:** the very low 108-site kagome energy published in Phys. Rev. X 15, 011047 (2025) is a sampling error. Single spin flips leave the sector of zero total spin along z, so nearly all moves are refused and the chains freeze. Sampling the same network with spin exchanges puts it about 3.5% above DMRG.

**What we use it for:** do not take that paper's 108-site value (1.78% below DMRG) as a target. It is also a model for our own checks: evaluate a trained state again with a second kind of move, and look at acceptance and R-hat together.

**Watch out for:** the comment tested one symmetry sector, not the one where the paper found its lowest state; the authors argue that the same freezing must occur there.

**Energies against the listed ones:** the retrained network reaches a total of about -45.6, or -0.422 per site (our division), against the listed -0.436788. The DMRG line at about -47.3 (-0.438 per site) is the published reference; the kagome papers of November 2026 treat it as an extrapolated value, so it isn't a bound to beat.

**On our CPUs:** nothing to run. The check costs one extra sampling run of a finished state.
