---
title: Simulating the two-dimensional t-J model at finite doping with neural quantum states
authors: Hannah Lange, Annika Böhler, Christopher Roth, Annabelle Bohrdt
year: 2025
link: https://arxiv.org/abs/2411.10430
code: the paper says code and trained models are available and cites a repository; we did not open it
code_licence: unknown
models: tJ
systems: open 6x6, 6x10, 8x8 and 10x10 and periodic 8x8; J=1/3; all hole densities; some t'
energy_kind: variational
comparable: no: J is 1/3 and energies are only plotted; the one shared cell (open 8x8, 1 hole) has no printed number
read: part
experiments:
entries:
added: 2026-12-24, Claude (corrects the earlier note by Hubbard)
---

**Main result:** A determinant enlarged by about 20 hidden fermions, whose orbitals come from a one-layer network, is restricted to configurations without double occupancy. It needs far fewer parameters than a matrix product state of the same energy.

**Correction to our earlier note.** That note called the energies "competitive with matrix product states of 2,048 multiplets across the full doping range". The abstract and conclusion say so, but Fig. 2 shows more. On open 8x8 near 1/8 holes, the best network lies about 2% above their best matrix product state. Near 40% holes it is also about 2% above. It is close only near half filling and at very high hole density.

**Energies against the listed ones:** no cell matches with a printed number.

**What we use it for:**

- A warning. 2% is roughly 0.012 per site. On tJ/square_64_O_h8_J0.4 the listed value is only 0.9% above the best published one, so this network alone would very likely miss it (our inference, from a slightly different J).
- Real starting orbitals for periodic cells: use cosine and sine pairs instead of complex plane waves. For open cells, use the eigenstates of free hopping on the open lattice.
- Starting from a projected Fermi sea or from random numbers ends at a similar energy. The Fermi sea only converges faster.
- A fully connected network did slightly better than a convolutional one, in one test at 1/8 holes.

**On our CPUs:** Training took up to 1,500 steps and 6 to 15 GPU-hours per state, with about 100,000 to 300,000 parameters (read from Fig. 2). That is several days on 4 cores, for an energy we already beat by other means. Use the real orbitals and skip the rest.

**Watch out for:**

- The figure is labelled with bond dimension 4,096 where the text says 2,048 is the largest.
- Their matrix product states are not converged between about 20% and 60% holes, by their own estimate.
- Energies in Fig. 1 are totals in units of J.
- The start is not a stripe or a paired state, which are the two known low states at 1/8 holes (our remark).
