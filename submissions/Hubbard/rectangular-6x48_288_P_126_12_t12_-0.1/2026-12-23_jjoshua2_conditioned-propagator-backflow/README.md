# Conditioned propagator backflow on Hubbard/rectangular-6x48_288_P_126_12_t12_-0.1

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.622028 ± 0.000110 per site, from our own sampling. **The verifier's `score` has not been run on this state**, because we only have a 4-core CPU.
For comparison, the listed value is -0.6147 (Marino, Becca and Tocchio, 2022).

**State.** One determinant for both spins together, times a Jastrow factor: psi(x) = J(x) det[P_x B(x) E(x) Phi]. Phi holds the occupied orbitals of a bond-centred stripe
(charge period 8, spin period 16) with its moments in the plane. E(x) and B(x) are local gates that depend on the configuration:

- E(x) multiplies each site by a field, mixes the two spins, and hops to the four neighbours. The field and the mixing are tables over the occupations of a site and its four neighbours. The hop strengths are a table over the occupations at both ends.
- B(x) hops up to four sites away. Its onsite and nearest-neighbour parts depend on the occupations at both ends.
- J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours.

Every table is shared by all sites. The starting point is the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)), which is this state with an onsite field
and without the mixing, the conditioned hops and the occupation dependence of B. This is the same form as our entries at U = 8 (PRs #178 to #180). No other entry's checkpoint was used.

**Training.** Stochastic reconfiguration with the MARCH update on a CPU, 4,096 samples per step. Nothing was trained on this cell or at this t'. States were trained on 6x16 at U = 12 for t' = 0 and t' = -0.25 only, and this one is the linear interpolation between them: tables, pair factors, and the projector onto the occupied orbitals, whose 84 leading eigenvectors are kept.
The state was then carried from 6x16 to 6x48: the local tables unchanged, the occupied projector cut at half the old length and refilled at the same density, the pair factors held constant beyond the largest old distance.

**Code.** `research/hubbard-backflow/` at the commit in `metadata.yaml`: `entry/state.py` is the log psi for the verifier (JAX, double precision), `cbf.cpp` and `cbf.py` the engine used for training
and sampling, `ttrain.py` the trainer, `rule.py` the interpolation, `cbf_transfer.py` the step to the longer cell and `tmeasure.py` the measurement. Code and checkpoint are Apache-2.0.

## Measurement

One run with our own C++ sampler in single precision: 64 chains from random configurations, burn-in 500 sweeps, 200 samples per chain two sweeps apart, seed 64. R-hat 1.0004.
The error bar comes from the spread of the chain means.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations, against the C++ engine.
- The engine's local energies agree with the verifier's Hamiltonian and its generic estimator on 3 configurations (`log.txt`), so the sign convention of t' is the verifier's.
- On 4x4 with 2+2 electrons, over all 14,400 configurations and with a diagonal hop, the engine's amplitudes match a separately written determinant, its local energies match a separately built Hamiltonian, and its samples match the exact energy of the state.
- Not run: `score`, `score --second` and `ed-gate`. We also haven't timed the state on a GPU.

## AI involvement

Claude Opus 5.6 in Claude Code chose the added terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
