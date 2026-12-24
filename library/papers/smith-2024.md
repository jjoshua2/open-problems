---
title: Unified variational approach description of ground-state phases of the two-dimensional electron gas
authors: C. Smith, Y. Chen, R. Levy, Y. Yang, M. A. Morales and S. Zhang
year: 2024
link: https://doi.org/10.1103/PhysRevLett.133.266504
code: none found
code_licence:
models: HEG2D
systems: unpolarized, N 56 in a rectangular cell that fits a triangular crystal, Gamma, rs 20 to 50 (supplement Table I); checks at N 58 square and N 120
energy_kind: variational, projected
comparable: no for our square cells. The tabulated N 56 cell is rectangular, and the N 58 square energies are not printed
read: part
experiments:
entries:
added: 2026-12-24, Claude (corrected version of the note of 2026-12-23)
---

**Main result:** One message-passing state with several plane waves in every orbital covers fluid and crystal. It turns into a crystal by itself at rs 37 ± 1. In the fluid, spins show short-range antiferromagnetic order along one of the cell axes. In µHa per electron at rs 20, 30, 40 and 50 it gives -46370 ± 20, -31970 ± 10, -24451 ± 2 and -19829 ± 1. Their backflow diffusion results are -46342 ± 1 and -31949.3 ± 0.6 for the fluid at rs 20 and 30, and -24449.6 ± 0.4 and -19828.3 ± 0.3 for the crystal at rs 40 and 50.

**What we use it for:** Two points about the form of the state. First, each orbital mixes up to 3N plane waves. In the liquid fewer than 40 percent of the wave vectors carry a sizeable weight. Our orbitals each keep one plane wave, multiplied by factors that depend on the surroundings. Second, several different states lie within about 0.01 percent of the lowest energy, so a run can settle in the wrong one without an obvious sign.

**Watch out for:**

- **Check the cell before comparing.** The N 56 cell suits the crystal, a square cell frustrates it.
- The gain over the better diffusion energy is only 1 to 3 µHa at rs 40 and 50. At rs 20 and 30 it is 28 ± 20 and 21 ± 10, so it is barely resolved.
- In the crystal the spins start in an antiferromagnetic pattern, so its stripe order is partly built in.
- Our own work found that ordinary training settles in wrong long-range spin correlations at low density, and that curvature-scaled steps repair it. The paper used SPRING, so part of its spin pattern could be a training effect (our inference).
- The arXiv title differs from the journal title.

**Energies against the listed ones:** No cell matches.

**On our CPUs:** Fewer than 50,000 parameters, three message rounds of width 32, 1,024 walkers, 20 sampling moves per step, SPRING with damping 0.001 and momentum 0.9. As a whole it is too heavy. The mixing of plane waves in the orbitals can be taken alone, restricted so that the total momentum stays zero.

**Read:** arXiv version 1 with supplement; the journal version was not compared.
