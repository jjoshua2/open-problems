---
title: Ground state of the S=1/2 pyrochlore Heisenberg antiferromagnet: A quantum spin liquid emergent from dimensional reduction
authors: R. Pohle, Y. Yamaji, M. Imada
year: 2023
link: https://arxiv.org/abs/2311.11561
code: https://github.com/issp-center-dev/mVMC (the program used)
code_licence: unknown
models: Heisenberg, J1J2
systems: pyrochlore, periodic, cubic cells of 16 sites: 128, 432 and 1024 sites; also a two-dimensional reduced lattice
energy_kind: variational, extrapolated
comparable: yes: S.S operators, per site, same cubic cells; it is the source of the listed 128-, 432- and 1024-site values
read: part
experiments: 
entries:
added: 2026-12-24, Claude
---

**Main result:** pair states with a 16-site pattern, projected on spin parity and point group and improved by one Lanczos step, hold the listed values at 128, 432 and 1024 sites. The plain pair state hardly depends on size (-0.4860, -0.4853, -0.4854). At 128 sites a restricted Boltzmann machine (a small neural correlator) on top gains 0.0031, about two thirds of what a Lanczos step gives, and the two together 0.0063. They did not report it at 432 or 1024 sites. Also, the Lanczos gain falls from 0.0032 at 432 sites to 0.0026 at 1024.

**What we use it for:** **the neural correlator is the piece we lack.** We found no mention of one in our pyrochlore and shuriken logs. It multiplies the pair state, trains together with it, and leaves our factor usable on top. The 1024-site cell is also open. Our factor gained 0.0043 at 256 and 0.0040 at 432 sites to first order. On a pair state as good as theirs, that gives about -0.4894 to -0.4897, against the listed -0.48800 (our estimate). The start they recommend is simple: amplitude 1 on the bonds of the dimer pattern in which the most hexagons can flip, on one kind of tetrahedron only, plus random numbers up to 0.1 everywhere. It converged fastest. Random starts can stick: two of three stopped 0.0045 higher.

**Watch out for:** the tables give variance-extrapolated values near -0.4921 next to the variational ones; those aren't bounds. Their mean-field fit with 14 numbers (7 hoppings, 7 pairings) was made for the two-dimensional reduced model at J2 = J1, not for the pyrochlore. It is an example of compressing pair amplitudes, not a ready start.

**Energies against the listed ones:** 

| Cell | Pair state | Best variational | Listed | Ours |
|---|---:|---:|---:|---:|
| cubic 2x2x2, 128 | -0.486024(3), with the correlator -0.489089(2) | -0.49229(7) | -0.49229 | -0.492643(24) |
| cubic 3x3x3, 432 | -0.485302(8) | -0.48851(3) | -0.48851 | -0.48877(18), own sampling |
| cubic 4x4x4, 1024 | -0.48537(1) | -0.48800(1) | -0.488002 | not tried |

Their 432-site pair state is about 0.0016 below ours (-0.4837(2)), so our fit there is short, not the kind of state.

**On our CPUs:** pair amplitudes with a 16-site period are 16 N numbers: 16,384 at 1024 sites. Fitting all of them on 4 cores is heavy; short-range pairs only, or the 224-number mean field of Cheng and Li, is the cheaper way in. Scoring may be the real limit: we judged the 972-site kagome cell too heavy for 4 cores and 16 GB and never ran the verifier on it.

**Read:** variational method, choice of start, mean-field fit, and all energy tables of the supplement.

**Our work on it:** claims [X-spin-phase-map](../../claims/X-spin-phase-map.md), [X-pyrochlore-128-sum](../../claims/X-pyrochlore-128-sum.md).
