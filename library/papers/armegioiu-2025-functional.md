---
title: Functional neural wavefunction optimization
authors: V. Armegioiu, J. Carrasquilla, S. Mishra, J. Muller, J. Nys, M. Zeinhofer and H. Zhang
year: 2025
link: https://arxiv.org/abs/2507.10835
code: none found
code_licence:
models: TFIsing, Heisenberg
systems: square Ising 4x4 and 10x10, square Heisenberg 10x10
energy_kind: variational
comparable: no, no electron gas
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** The authors derive the known optimizers as projections of steps in the full space of wave functions, and obtain a new one, projected inverse iteration. The step is -(H - tau S + eps)^-1 g, with H the Hamiltonian between parameter derivatives, S their overlap and tau a fixed energy below the ground-state energy E0. In the ideal case each step shrinks the energy error by ((E0-tau)/(E1-tau))^2, where E1 is the first excited level. If tau is close to E0 this is fast even when the gap is small, while ordinary reconfiguration slows down with the gap. The natural learning rate is between 0.5 and 1. The tests compare it with ordinary reconfiguration on spin lattices with a transformer of 18,140 parameters.

**What we use it for:** A rule for the one free number in our curvature steps. Our matrix is H plus (S + damping)/step. The factor in front of S should then be an energy: E0 minus tau, a few times the lowest soft excitation (our inference). For the gas we know that energy: total target energy minus current energy bounds it from one side, and the slowest spin wave gives the scale. It would replace a hand-set step for each density.

**Watch out for:**

- With few samples, tau equal to E0 was unstable. Values 1.2 to 1.6 times E0 worked. That factor belongs to their energies and must not be carried over to the gas, where E0 is an arbitrary large number compared with the gaps (our inference).
- No fermion or continuum test.
- The estimate of the shrinking factor assumes that the state can follow the ideal step.

**Energies against the listed ones:** No cell matches.

**On our CPUs:** The paper uses 4,096 to 32,768 samples. In our trainer the matrices already exist, so the change is only the factor in front of S. A comparison on 26 electrons at 1 to 3 seconds per step would take minutes to an hour (our estimate).

**Read:** most; some proofs skimmed.
