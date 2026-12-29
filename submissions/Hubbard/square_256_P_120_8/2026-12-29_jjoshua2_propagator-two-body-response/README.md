# Propagator backflow with a two-body response on Hubbard/square_256_P_120_8

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy **-0.641335 ± 0.000018** per site, from our own two full runs of `score` in a patched copy of the verifier (v1.14.3 with its burn-in sweeps switched on, see Measurement). Both use the first sampler, with different seeds. They agree within 0.3 combined standard errors, and the energy is their inverse-variance average. **They are not an independent verifier pair**, since the second sampler hasn't been run on this state. QMBL has not measured this state yet.
The listed variational value is -0.640529 ± 0.000049 (variational auxiliary-field Monte Carlo, VarBench dataset). This state is 0.00081 lower, 15.4 combined standard errors by our own measurement. We know of no other entry on this cell.

**State.** 120 up and 120 down electrons on the periodic 16x16 cell, U = 8: psi(x) = psi0(x) [c0 + sum_k c_k f_k(x)]. It is the form of our 6x48 entries [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221) and [#222](https://github.com/quantum-many-body-leaderboard/open-problems/pull/222).

- psi0 = J(x) det[R(x) Phi] is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)): one determinant for both spins on a bond-centred stripe (charge period 8, spin period 16) with its moments in the plane. R(x) applies a local field and a local transverse field, each a table over a site and its four neighbours, then a hopping kernel of up to three steps that depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and tables over neighbouring sites. 1,275 trained numbers.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the determinant and divided by it: density, spin, density times moment, hops with a spectator electron, pair hops, and the one-electron operators. Their creation and annihilation parts are smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the place in the stripe. 792 trained numbers.

The second factor follows entry [#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118) (scidis, MIT licence), whose state has a linear two-body response of this kind. No parameter of #118 is used, and no published parameters for psi0 either: its orbitals start from a mean-field stripe with two hand-set constants, and its tables from a plain hopping kernel and a constant field.

**Training.** On a CPU, mostly on smaller cells. The state was trained on 6x16 with 44+44 electrons (the start of [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221)), then for 40 steps on 8x16 with 60+60 electrons, which has the same share of holes as this cell (1/16), to about -0.6411 per site. All local numbers were then carried to 16x16 as they are, with the orbitals rebuilt on the 16x16 mean-field stripe and c0 fitted again. That state, with no training on 16x16, has -0.64131 ± 0.00027 in our own sampling. Then stochastic reconfiguration of all numbers on 16x16, 14 steps of 6,144 samples. The checkpoint is the average over the last steps.

**Code.** `research/hubbard-16x16-few-holes/entry/16x16_120/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier. On a machine with a GPU it runs `jax_host.py`, otherwise `fast_host.cpp` (compiled on first use, needs g++ and NumPy), both in double precision. The training code is two folders up. Code and checkpoint are Apache-2.0.

## Measurement

| run | samples | energy per site | status |
|---|---|---|---|
| patched `score`, first sampler, seed 1 | 131,072 | -0.641341 ± 0.000025 | qualified, all tests pass |
| patched `score`, first sampler, seed 2 | 131,072 | -0.641330 ± 0.000026 | qualified, warn: tails |
| own sampler, 128 chains from random configurations | 8,192 | -0.641571 ± 0.000102 | split R-hat 1.003 |

The run with seed 2 has a warning, tails: a few local energies lie far out (Hill tail index 2.66), so its error bar settles more slowly. All other tests pass.

The scorer was a patched copy of v1.14.3, with three changes of ours. None of them touches how energies or error bars are computed:

- its 256 burn-in sweeps are switched on, the fix in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4), because with NetKet 3.22.4 the verifier skips them on lattice models;
- it saves after every block and can continue after a stop. The run with seed 1 was stopped once and continued;
- it doesn't round configurations that are integers already, only to save time.

The unmodified verifier hasn't been run on this state.

The runs above used the C++ on a CPU.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations (largest difference 7e-14 for the C++, 2e-13 for the JAX version, output in `log.txt`).
- The JAX version gives the same log psi as the C++ on 1,202 connected configurations (largest difference 2.1e-12) and along chains (3.7e-11). Inside the verifier, with 8 chains and the same seed, both give the same chains and the same local energies to 1e-13 relative. **We had no GPU, so all of this ran on a CPU.**
- The verifier's two local-energy evaluations agree on this state to 7e-12.
- Crowded starts: 16 chains each from all pairs in one block, all holes together, up and down spins apart, and all pairs on one sublattice, every one after 40 random hops, because the exact arrangements make the determinant singular. All begin at far lower weight. After 140 sweeps the last three had the energy and log psi of the random starts; the chains from one block of pairs were still climbing. No region with more weight was found.
- Not run: `ed-gate`, and a timing on a GPU.

## Running it

It needs NumPy and g++, and nothing beyond the verifier's own JAX for the GPU. Where JAX sees a GPU, the state first compares four configurations with the C++ and goes back to the CPU if they differ or the GPU fails.
We expect one measurement to take about 1 to 2.5 hours on an A100. That is an estimate from operation counts, not a timing. It takes about 3 GB of GPU memory next to the verifier's own; if both don't fit, set `XLA_PYTHON_CLIENT_MEM_FRACTION` below 0.75 for the verifier.
On 4 CPU cores one takes about 2 to 3 hours when nothing else runs. On 16 GB pass `--chunk-size 49152`.

## AI involvement

Claude in Claude Code chose the form, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
