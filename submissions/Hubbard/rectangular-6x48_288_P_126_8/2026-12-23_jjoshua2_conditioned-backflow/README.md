# Conditioned propagator backflow on Hubbard/rectangular-6x48_288_P_126_8

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.754349 ± 0.000087 per site, from our own sampling. **The verifier's `score` has not been run on this state**, because we only have a 4-core CPU.
The best verified entry is -0.749103 ± 0.000037 (PR #29). Our value also lies 0.0004 per site below the listed fixed-node GFMC energy, -0.75398 ± 0.00002, so please run the second measurement (`--second`).

**State.** One determinant for both spins together, times a Jastrow factor: psi(x) = J(x) det[P_x B(x) E(x) Phi]. Phi holds the occupied orbitals of a bond-centred stripe
(charge period 8, spin period 16) with its moments in the plane. E(x) and B(x) are local gates that depend on the configuration:

- E(x) multiplies each site by a field, mixes the two spins, and hops to the four neighbours. The field and the mixing are tables over the occupations of a site and its four neighbours. The hop strengths are a table over the occupations at both ends.
- B(x) hops up to four sites away. Its onsite and nearest-neighbour parts depend on the occupations at both ends.
- J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours.

Every table is shared by all sites. The starting point is the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)), which is this state with an onsite field
and without the mixing, the conditioned hops and the occupation dependence of B. Our code gives -0.75168 ± 0.00005 for that form on 6x16 at the same filling; the paper gives -0.75118 ± 0.00004.
No other entry's checkpoint was used.

**Training.** Stochastic reconfiguration with the MARCH update on a CPU, on the smaller cells only, with 3,072 to 8,192 samples per step. Nothing was trained on this cell. The parameters were trained on 6x16 and then on 6x32, and carried over: the local tables unchanged, the occupied projector cut at half the old length and refilled at the same density, the pair factors held constant beyond the largest old distance.

**Code.** `research/hubbard-backflow/` at the commit in `metadata.yaml`: `entry/state.py` is the log psi for the verifier (JAX, double precision), `cbf.cpp` and `cbf.py` the engine used for training
and sampling, `ttrain.py` the trainer, `tmeasure.py` the measurement and `transfer.py` the step to a longer cell. Code and checkpoint are Apache-2.0.

## Measurement

One run with our own C++ sampler in single precision: 64 chains from random configurations, burn-in 600 sweeps, 240 samples per chain two sweeps apart, seed 61. R-hat 1.0008.
The error bar comes from the spread of the chain means.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations, against the C++ engine.
- The engine's local energies agree with the verifier's Hamiltonian and its generic estimator to 4e-12 on 3 configurations.
- On 4x4 with 2+2 electrons, over all 14,400 configurations, the engine's amplitudes match a separately written determinant, its local energies match a separately built Hamiltonian, and its samples match the exact energy of the state.
- Not run: `score`, `score --second` and `ed-gate`. We also haven't timed the state on a GPU.

## AI involvement

Claude Opus 5.6 in Claude Code chose the added terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
