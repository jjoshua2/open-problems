---
title: Pinwheel valence-bond-crystal ground state of the spin-1/2 Heisenberg antiferromagnet on the shuriken lattice
authors: N. Astrakhantsev, F. Ferrari, N. Niggemann, T. Müller, A. Chauhan, A. Kshetrimayum, P. Ghosh, N. Regnault, R. Thomale, J. Reuther, T. Neupert, Y. Iqbal
year: 2021
link: https://arxiv.org/abs/2110.08198
code: mVMC
code_licence: unknown
models: Heisenberg
systems: shuriken (square-kagome), periodic, 96, 216 and 384 sites
energy_kind: variational, extrapolated
comparable: yes at 96, 216 and 384 sites; energies at 216 and 384 appear only in a figure
read: part
experiments: 
entries:
added: 2026-12-24, Claude
---

**Main result:** among projected hopping states on 96 sites, the pinwheel bond crystal with a 24-site cell is best, then the crystal of six-site loops; both beat every uniform flux pattern. The order of the two crystals flips when double occupancy is projected out, so mean-field energies are no guide here.

**What we use it for:** a check on our shuriken starts. A pinwheel start (strong bonds on the pinwheel dimers, period 2 x 2 cells) needs few numbers and has the right order from the outset. Their long-range pair state adds full point-group and 2 x 2 translation sums and spin projection; that sum over symmetric copies is what helped us at 128 pyrochlore sites, and our shuriken logs don't mention it.

**Watch out for:** an iPEPS study (arXiv 2211.16932) is said to mention a dimer-model argument for the six-loop crystal, so keep both starts. We read that iPEPS paper only through a search summary.

**Energies against the listed ones:** 

| State on 96 sites | Projected energy |
|---|---:|
| pinwheel crystal | -0.43333(1) |
| six-loop crystal | -0.43009(1) |
| uniform, no flux | -0.42714(2) |
| Dirac state (0, 0, pi) | -0.41720(3) |
| listed value | -0.43826(1) |
| ours, second-order factor | -0.439982(16) |

These are plain states without Lanczos steps, so they lie above the listed value.

**On our CPUs:** all within reach. The paper's pair state has 144 L^2 numbers (9,216 at 384 sites, by its formula). The point-group sum multiplies the cost of each amplitude by the number of copies, 8 for the point group alone and 32 with the 2 x 2 shifts.

**Read:** energy table, variational sections of the text and supplement.

**Our work on it:** claims [X-pyrochlore-shuriken](../../claims/X-pyrochlore-shuriken.md).
