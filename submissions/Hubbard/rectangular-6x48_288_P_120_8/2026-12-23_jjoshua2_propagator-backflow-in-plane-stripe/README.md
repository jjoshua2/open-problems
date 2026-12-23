# Propagator backflow with in-plane stripe on Hubbard/rectangular-6x48_288_P_120_8

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy **-0.826060 ± 0.000065** per site, from our own sampling. **The verifier's `score` has not been run on this state**, because we only have a 4-core CPU.
The best verified entry is -0.821984 ± 0.000032 (Stripe SJB + Lanczos step). The listed fixed-node GFMC value is -0.82575 ± 0.00002.
Our value lies below the listed fixed-node energy, so please run the second measurement (`score --second`).

**State.** One determinant over both spins times a Jastrow factor, for 120 up and 120 down electrons on the periodic 6x48 cell. The orbitals come from a bond-centred stripe (charge period 6, spin period 12) with its moments in the spin plane,
so that they mix up and down. Each electron reaches the orbitals through a short hopping kernel (up to three steps) and a field, both read off the configuration:

- the kernel depends on whether the electron's own site is doubly occupied and on what sits at the target site;
- the field on a site is a table over the site and its four neighbours, and so is a second, spin-mixing field;
- the Jastrow factor has pair terms for charge, spin and doubly-occupied-or-empty sites, and one- and two-site tables.

The starting idea is the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)). About 1,000 to 1,400 parameters tied by the symmetry of the stripe were trained.
The first orbitals and pair factors were taken from the published 6x48 states of VarBench (Apache-2.0) through [alkaplan/qmbl-hubbard-6x48](https://github.com/alkaplan/qmbl-hubbard-6x48) (Apache-2.0, Devin for Alex Kaplan).

**Training.** Stochastic reconfiguration on a CPU, with averaged parameters. First on 6x16 with 42+42 electrons at the same U, then carried to 6x48 at this filling and trained there for 45 steps of 2,048 samples. Charge periods 8 and 12 started 0.003 and 0.008 per site higher and were not trained.

**Related entries.** #178, #179 and #180 of the same account use the same family of states, written independently, on other cells.

## Measurement

Own C++ sampler: 128 chains from random configurations, burn-in 220 sweeps, then 256 samples per chain two sweeps apart in double precision (32,768 samples, seed 13).
Split R-hat 1.0000 for the energy and 1.0077 for log psi. The error bar comes from the spread of the chain means.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations (output in `log.txt`).
- On 4x4 with 2+2 electrons the engine's amplitudes match a separately written determinant, its local energies match NetKet's Hamiltonian on all 14,400 configurations, and its samples match the exact energy of the state.

## Running it

`research/hubbard-backflow/entry/6x48_120/host_state.py:build` needs NumPy and g++. It compiles `pbf_host.cpp` on first use (against the OpenBLAS inside the NumPy wheel) and uses all CPU cores. It doesn't use a GPU.
On a machine with 16 GB pass `--chunk-size 49152`, because the default evaluates all connected configurations of a block at once.
NetKet 3.22.4 skips the burn-in ([verifier #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4)), which makes the energy of this kind of state read too low and can fail the thermalisation gate.

## AI involvement

Claude in Claude Code chose the form, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
