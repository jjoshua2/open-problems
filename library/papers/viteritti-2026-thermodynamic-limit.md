---
title: Approaching the Thermodynamic Limit with Neural-Network Quantum States
authors: Luciano Loris Viteritti, Riccardo Rende, Subir Sachdev, Giuseppe Carleo
year: 2026
link: https://arxiv.org/abs/2602.02665
code: none noted
code_licence: 
models: Heisenberg, J1J2
systems: triangular L = 18, 24, 30, 42 periodic; square J1-J2 20x20 periodic at J2 = 0.5
energy_kind: variational, extrapolated
comparable: yes, the four triangular values are the listed ones
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** A transformer state is trained without symmetry, then summed over translations, then over the full point group. Each stage lowers both the energy and its variance, which gives three points for a straight-line fit to zero variance. For the triangular lattice the energies for L = 18, 24, 30, 42 are -0.551703, -0.551602, -0.551528 and -0.551429, each with error 1e-6. The fits give -0.55200, -0.55189, -0.55180 and -0.55171.

**What we use it for:** A recipe for estimating how much room is left in a trained state from symmetry sums alone, with no new training. The record book already uses these extrapolated numbers as targets.

**Watch out for:** The fit is not a variational bound. It also assumes that all three points lie on the straight part of the curve. A symmetry sum costs one evaluation per group element, which on large cells can exceed the verifier's time limit.

**Energies against the listed ones:**

| Cell | Theirs | Listed | Difference |
|---|---|---|---|
| Heisenberg/triangular_324_P | -0.551703 | -0.551703 | 0, this is the source |
| Heisenberg/triangular_576_P | -0.551602 | -0.551602 | 0 |
| Heisenberg/triangular_900_P | -0.551528 | -0.551528 | 0 |
| Heisenberg/triangular_1764_P | -0.551429 | -0.551429 | 0 |

For J1J2/square_400_P_0.5 the paper's extrapolated value is -0.49684(1), against a listed variational value of -0.4967987. That leaves about 4e-5 of room.

**On our CPUs:** about 450,000 parameters, 16,384 samples a step, 5,000 + 500 + 100 steps, and about 25,000 GPU hours in total. We can use the projection and fit, not the state.

**Square J1-J2, 20x20, J2 = 0.5:** the energies are -0.496375(1) with no symmetry, -0.496698(1) with all translations and -0.496732(1) with the point group as well. Averaging alone is worth 3.6e-4 per site, about three quarters of what the plain network misses (our arithmetic, against their extrapolation). The listed value is 6.7e-5 lower than their best and comes from [fan-2026-cnn-mps](fan-2026-cnn-mps.md). A network that is already invariant gains nothing.

**Triangular lattice, room for our factor:** a projected state with a Jastrow factor has -0.54542(1) at 324 sites, 0.0066 above the extrapolated energy. On the J2 = 0.125 cells our factor closed about three quarters of that kind of gap. The same share here gives about -0.5505, short of the listed -0.551703 (our arithmetic). The paper's sign study says that no simple local sign rule survives at large size.

**Read:** method, tables and training cost; not every appendix.
