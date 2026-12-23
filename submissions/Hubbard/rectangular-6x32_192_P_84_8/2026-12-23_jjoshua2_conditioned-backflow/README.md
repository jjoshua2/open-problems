# Conditioned propagator backflow on Hubbard/rectangular-6x32_192_P_84_8

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.754454 ± 0.000050 per site, from our own sampling. **The verifier's `score` has not been run on this state**, because we only have a 4-core CPU.
The listed value is -0.7483 (VMC, no error bar given).

**State.** One determinant for both spins together, times a Jastrow factor: psi(x) = J(x) det[P_x B(x) E(x) Phi]. Phi holds the occupied orbitals of a bond-centred stripe
(charge period 8, spin period 16) with its moments in the plane. E(x) and B(x) are local gates that depend on the configuration:

- E(x) multiplies each site by a field, mixes the two spins, and hops to the four neighbours. The field and the mixing are tables over the occupations of a site and its four neighbours. The hop strengths are a table over the occupations at both ends.
- B(x) hops up to four sites away. Its onsite and nearest-neighbour parts depend on the occupations at both ends.
- J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours.

Every table is shared by all sites. The starting point is the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)), which is this state with an onsite field
and without the mixing, the conditioned hops and the occupation dependence of B. Our code gives -0.75168 ± 0.00005 for that form on 6x16 at the same filling; the paper gives -0.75118 ± 0.00004.
No other entry's checkpoint was used.

**Training.** Stochastic reconfiguration with the MARCH update on a CPU, with 3,072 to 8,192 samples per step. All parameters were trained: first on 6x16 (about 250 steps for the published form, then the added terms), then carried to 6x32 and trained there for 111 steps.

**Code.** `research/hubbard-backflow/` at the commit in `metadata.yaml`: `entry/state.py` is the log psi for the verifier (JAX, double precision), `cbf.cpp` and `cbf.py` the engine used for training
and sampling, `ttrain.py` the trainer, `tmeasure.py` the measurement and `transfer.py` the step to a longer cell. Code and checkpoint are Apache-2.0.

## Measurement

Three separate runs with our own C++ sampler, each from random configurations after a burn-in, pooled by sample count:

| precision of the running inverse | samples | energy per site | R-hat |
|---|---|---|---|
| single | 25,600 | -0.754371 ± 0.000080 | 0.9998 |
| double, seed 71 (64 chains, burn-in 400 sweeps) | 12,800 | -0.754742 ± 0.000114 | 0.9998 |
| double, seed 72 (64 chains, burn-in 400 sweeps) | 33,280 | -0.754408 ± 0.000078 | 1.0003 |

The runs scatter a little more than their error bars suggest (chi-squared 7.8 for 2 degrees of freedom), so the pooled error bar may be slightly small.
The error bar comes from the spread of the chain means.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations, against the C++ engine.
- The engine's local energies agree with the verifier's Hamiltonian and its generic estimator to 1e-11 on 6 configurations.
- On 4x4 with 2+2 electrons, over all 14,400 configurations, the engine's amplitudes match a separately written determinant, its local energies match a separately built Hamiltonian, and its samples match the exact energy of the state.
- Not run: `score`, `score --second` and `ed-gate`. We also haven't timed the state on a GPU.

## AI involvement

Claude Opus 5.6 in Claude Code chose the added terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
