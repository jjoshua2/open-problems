# Propagator backflow with a two-body response on Hubbard/rectangular-6x48_288_P_132_8

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy **-0.682917 ± 0.000017** per site, from two runs of the official verifier (`score` and `score --second`) with its burn-in sweeps switched on.
The best verified entry is -0.672992 ± 0.000038 (#30). The listed constrained-path AFQMC value is -0.6862 ± 0.0002; it is a projection, not an upper bound.

**Update.** This entry first gave -0.680006 ± 0.000055, for a propagator backflow without the two-body response.

**State.** 132 up and 132 down electrons on the periodic 6x48 cell, U = 8: psi(x) = psi0(x) [c0 + sum_k c_k f_k(x)]. It is the form of our 6x16 entry [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225).

- psi0 = J(x) det[R(x) Phi] is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)): one determinant for both spins on a bond-centred stripe (charge period 8, spin period 16) with its moments in the plane. R(x) applies a local field and a local transverse field, each a table over a site and its four neighbours, then a hopping kernel of up to three steps that depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and tables over neighbouring sites. 1,275 trained numbers.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the determinant and divided by it: density, spin, density times moment, hops with a spectator electron, pair hops, and the one-electron operators. Their creation and annihilation parts are smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the place in the stripe. 792 trained numbers.

The second factor follows entry [#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118) (scidis, MIT licence), whose state has a linear two-body response of this kind. No parameter of #118 is used.
No published parameters were used for psi0 either: its orbitals start from a mean-field stripe with two hand-set constants (charge modulation 0.05, spin modulation 0.5), and its tables from a plain hopping kernel and a constant field.

**Training.** Mostly on a smaller cell with the same share of holes (1/12), 6x16 with 44+44 electrons. There the determinant was first fitted alone, then determinant and response were trained together for 60 steps to -0.6841 per site. All local numbers were then carried to 6x48 as they are, the orbitals rebuilt on the 6x48 mean-field stripe, and all c_k scaled by one fitted number (1.28). That state, with no training on 6x48, has -0.682701 ± 0.000116 in our own sampling. Then stochastic reconfiguration of all numbers on 6x48, 20 steps of 6,144 samples. The checkpoint is the average over the last steps.

**Code.** `research/hubbard-response-carried/entry/6x48_132/` at the commit in `metadata.yaml`: `host_state.py` is the log psi for the verifier. On a machine with a GPU it runs `jax_host.py`, otherwise `fast_host.cpp` (compiled on first use, needs g++ and NumPy), both in double precision. The training code is two folders up. Code and checkpoint are Apache-2.0.

## Measurement

| run | sampler | samples | energy per site | status |
|---|---|---|---|---|
| `score`, seed 7130481 | 64 chains, hops 0.75 and site exchanges 0.25 | 131,072 | -0.682908 ± 0.000024 | qualified, all gates pass |
| `score --second`, seed 2847193 | 128 chains, hops up to distance two 0.5 and site exchanges 0.5 | 131,072 | -0.682926 ± 0.000024 | qualified, modes: warn |

Combined by inverse variance. The runs differ by 0.5 combined standard errors. They took 5.1 and 5.6 hours on 2 CPU cores each.

Both runs used verifier v1.14.3 plus the fix in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4), because with NetKet 3.22.4 the verifier skips its 256 burn-in sweeps on lattice models.

Our own C++ sampler gave -0.682918 ± 0.000052 on 28,672 samples from 128 other chains (split R-hat 1.0007 for the energy and 1.0097 for log psi).

The warning (`modes`) says that 6 of the 128 chains of the second run have a median log|psi| at least 1 above the typical chain. log|psi| fluctuates by 6.5 within a chain, these chains move down to the values of the others and back during the run, and their energy is the same (-0.68286 ± 0.00011 against -0.68293). We see no separate region of weight.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations (largest difference 1.4e-13, output in `log.txt`).
- The verifier's local-energy estimators agree on this state to 1e-11.
- Chains started from all holes together or all pairs on one sublattice reach the energy of the random starts. Chains started from all pairs in one block, or with up and down spins apart, begin at far lower weight and were still climbing after 140 sweeps, when we stopped.
- The JAX version gives the same log psi as the C++: largest difference 1.7e-13 on 48 configurations (`logpsi-check`), 6.4e-12 on 1,202 connected ones. Inside the verifier, with 8 chains and the same seed, both give the same chains and the same local energies to 5e-10 relative. **We had no GPU, so all of this ran on a CPU, and the measurements above used the C++ version.**
- Not run: `ed-gate`, and a timing on a GPU.

## Running it

It needs NumPy and g++, and nothing beyond the verifier's own JAX for the GPU. Where JAX sees a GPU, the state first compares four configurations with the C++ and goes back to the CPU if they differ or the GPU fails.
We expect one measurement to take about 1.5 to 2.5 hours on an A100. That is an estimate from operation counts, not a timing. It takes about 3 GB of GPU memory next to the verifier's own; if both don't fit, set `XLA_PYTHON_CLIENT_MEM_FRACTION` below 0.75 for the verifier.
On 2 to 4 CPU cores one takes 5 to 6 hours. On 16 GB pass `--chunk-size 49152`.

## AI involvement

Claude in Claude Code chose the form, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
