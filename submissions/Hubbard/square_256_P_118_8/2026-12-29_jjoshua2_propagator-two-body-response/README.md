# Propagator backflow with a two-body response on Hubbard/square_256_P_118_8

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy **-0.672428 ± 0.000019** per site, from our own two full runs of `score` in a patched copy of the verifier (v1.14.3 with its burn-in sweeps switched on, see Measurement). Both use the first sampler, with different seeds. They agree within 1.8 combined standard errors, and the energy is their inverse-variance average. **They are not an independent verifier pair**, since the second sampler hasn't been run on this state. QMBL has not measured this state yet.
The listed variational value is -0.672148 ± 0.000052 (variational auxiliary-field Monte Carlo, VarBench dataset). This state is 0.00028 lower, 5.0 combined standard errors by our own measurement. We know of no other entry on this cell.

**State.** 118 up and 118 down electrons on the periodic 16x16 cell, U = 8: psi(x) = psi0(x) [c0 + sum_k c_k f_k(x)]. It is the form of our 6x48 entries [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221) and [#222](https://github.com/quantum-many-body-leaderboard/open-problems/pull/222).

- psi0 = J(x) det[R(x) Phi] is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)): one determinant for both spins on a bond-centred stripe (charge period 8, spin period 16) with its moments in the plane. R(x) applies a local field and a local transverse field, each a table over a site and its four neighbours, then a hopping kernel of up to three steps that depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and tables over neighbouring sites. 1,275 trained numbers.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the determinant and divided by it: density, spin, density times moment, hops with a spectator electron, pair hops, and the one-electron operators. Their creation and annihilation parts are smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the place in the stripe. 792 trained numbers.

The second factor follows entry [#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118) (scidis, MIT licence), whose state has a linear two-body response of this kind. No parameter of #118 is used, and no published parameters for psi0 either: its orbitals start from a mean-field stripe with two hand-set constants, and its tables from a plain hopping kernel and a constant field.

**Training.** On a CPU, mostly on smaller cells. The state was trained on 6x16 with 44+44 electrons (the start of [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221), 1/12 holes) and carried to 16x16 with all local numbers as they are; without training there it has -0.67205 ± 0.00029 in our own sampling. Two runs of stochastic reconfiguration on 16x16 followed, 16 steps of 4,096 samples from this state, and 14 steps of 6,144 samples from a blend with the state of our 120+120 cell (a quarter of its changes). Both ended at the same energy. Their numbers were averaged and trained for 10 more steps of 12,288 samples. The checkpoint is the average over the last steps.

**Code.** `research/hubbard-16x16-few-holes/entry/16x16_118/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier. On a machine with a GPU it runs `jax_host.py`, otherwise `fast_host.cpp` (compiled on first use, needs g++ and NumPy), both in double precision. The training code is two folders up. Code and checkpoint are Apache-2.0.

## Measurement

| run | samples | energy per site | status |
|---|---|---|---|
| patched `score`, first sampler, seed 1 | 131,072 | -0.672457 ± 0.000025 | qualified, all tests pass |
| patched `score`, first sampler, seed 2 | 131,072 | -0.672385 ± 0.000030 | qualified, warn: tails |
| own sampler, 128 chains from random configurations | 12,288 | -0.672381 ± 0.000079 | split R-hat 1.001 |

The run with seed 2 has a warning, tails: a few local energies lie far out (Hill tail index 2.94), so its error bar settles more slowly. All other tests pass.

The scorer was a patched copy of v1.14.3, with three changes of ours. None of them touches how energies or error bars are computed:

- its 256 burn-in sweeps are switched on, the fix in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4), because with NetKet 3.22.4 the verifier skips them on lattice models;
- it saves after every block and can continue after a stop;
- it doesn't round configurations that are integers already, only to save time.

The unmodified verifier hasn't been run on this state.

The runs above used the C++ on a CPU.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations (largest difference 7e-14, output in `log.txt`).
- The JAX version gives the same log psi as the C++ on 1,202 connected configurations (largest difference 1.1e-11) and along chains (1.8e-11). Inside the verifier, with 8 chains and the same seed, both give the same chains and the same local energies to 1e-13 relative. **We had no GPU, so all of this ran on a CPU.**
- The verifier's two local-energy evaluations agree on this state to 7e-12.
- Crowded starts: 16 chains each from all pairs in one block, all holes together, up and down spins apart, and all pairs on one sublattice, every one after 40 random hops, because the exact arrangements make the determinant singular. All begin at far lower weight. After 140 sweeps the chains from all holes together and from one sublattice had the energy and log psi of the random starts; those from spins apart had nearly arrived, and those from one block of pairs were still climbing. No region with more weight was found.
- Not run: `ed-gate`, and a timing on a GPU.

## Running it

It needs NumPy and g++, and nothing beyond the verifier's own JAX for the GPU. Where JAX sees a GPU, the state first compares four configurations with the C++ and goes back to the CPU if they differ or the GPU fails.
We expect one measurement to take about 1 to 2.5 hours on an A100. That is an estimate from operation counts, not a timing. It takes about 3 GB of GPU memory next to the verifier's own; if both don't fit, set `XLA_PYTHON_CLIENT_MEM_FRACTION` below 0.75 for the verifier.
On 4 CPU cores one takes about 2 to 3 hours when nothing else runs. On 16 GB pass `--chunk-size 49152`.

## AI involvement

Claude in Claude Code chose the form, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
