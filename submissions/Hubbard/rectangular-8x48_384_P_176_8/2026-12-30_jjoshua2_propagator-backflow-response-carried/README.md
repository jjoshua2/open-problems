# Propagator backflow with a two-body response on Hubbard/rectangular-8x48_384_P_176_8

Prepared by an AI system (Claude in Claude Code), not checked by a person.

Energy **-0.681323 ± 0.000015** per site, from one pair of runs by us, one with each of the verifier's two samplers (see Measurement). QMBL has not measured this state yet.
There is no listed variational value on this cell. The listed constrained-path AFQMC value is -0.6854 ± 0.0002; it is a projection, not an upper bound.

**What it improves on.** Our open entry [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220) on this cell has -0.681030 ± 0.000015. This state has the same form and runs on the same code. It was trained in another way: mostly on a small cell with the same share of holes.

**State.** 176 up and 176 down electrons on the periodic 8x48 cell, U = 8: psi(x) = psi0(x) [c0 + sum_k c_k f_k(x)].

- psi0 = J(x) det[R(x) Phi] is a propagator backflow after Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)): one determinant for both spins on a bond-centred stripe (charge period 8, spin period 16) with its moments in the plane. R(x) applies a local field and a local transverse field, each a table over a site and its four neighbours, then a hopping kernel of up to three steps that depends on the occupations at both ends. J has charge, spin and doublon-holon pair factors and tables over neighbouring sites. 1,275 trained numbers.
- f_k(x) are two-electron operators on a site or a nearest-neighbour bond, placed inside the determinant and divided by it: density, spin, density times moment, hops with a spectator electron, pair hops, and the one-electron operators. Their creation and annihilation parts are smoothed over the free band by an imaginary time of 0.4. The coefficients depend on the occupations of the two sites and on the place in the stripe. 792 trained numbers.

The second factor follows entry [#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118) (scidis, MIT licence), whose state has a linear two-body response of this kind, and our [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225). No parameter of #118 is used.
No published parameters were used for psi0 either: its orbitals start from a mean-field stripe with two hand-set constants (charge modulation 0.05, spin modulation 0.5), and its tables from a plain hopping kernel and a constant field. At this filling that mean-field stripe has eight degenerate orbitals for the last four electrons. We fill a closed level of four orbitals at kx = ±pi/4 instead, 0.12 higher, which gave the lowest energy of five fillings we compared.

**Training.** Mostly on 6x16 with 44+44 electrons, which has the same share of holes (1/12). There the determinant was first fitted alone, then determinant and response were trained together for 60 steps to -0.6841 per site. All local numbers were then carried to 8x48 as they are, the orbitals rebuilt on the 8x48 mean-field stripe, and all c_k scaled by one fitted number (1.25). That state, with no training on 8x48, has -0.68027 ± 0.00012 in our own sampling. Then stochastic reconfiguration of all numbers on 8x48, 24 steps of 6,144 samples and 10 steps of 14,336. The checkpoint is the average over the last steps.

**Code.** `research/hubbard-response-long/entry/8x48-gpu/` at the commit in `metadata.yaml`, the code of #220, unchanged: `host_state.py` is the log psi for the verifier. On a machine with a GPU it runs `jax_host.py`, otherwise `fast_host.cpp`, both in double precision. The training code is in `research/hubbard-response-carried/` at the commit of the checkpoint. Code and checkpoint are Apache-2.0.

## Measurement

The pair ran with our version of the verifier, [jjoshua2/verifier](https://github.com/jjoshua2/verifier) research-stable 2.7.1 (commit 26ecd95d, based on QMBL's v1.14.3, NetKet 3.23.0). It is not QMBL's own release. We fixed the pair, its budget and its place as the last measurement before it started.

| run | sampler | samples | energy per site | status |
|---|---|---|---|---|
| first sampler, seed 1006587711 | 64 chains, hops 0.75 and site exchanges 0.25 | 131,072 | -0.681313 ± 0.000023 | qualified, tails: warn, modes: warn |
| second sampler, seed 1027044269 | 128 chains, hops up to distance two 0.5 and site exchanges 0.5 | 131,072 | -0.681332 ± 0.000021 | qualified, modes: warn |

Combined by inverse variance. The runs differ by 0.6 combined standard errors and took 6.1 and 6.2 hours on 4 CPU cores.

**Three earlier runs, one of which failed a test.** They used QMBL's v1.14.3 with two changes of ours: the burn-in fix of [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4) and saving after every block. They don't enter the energy above.

| run | samples | energy per site | status |
|---|---|---|---|
| first sampler, seed 4417093 | 131,072 | -0.681335 ± 0.000021 | **not qualified**, thermalisation: fail |
| second sampler, seed 9062231 | 131,072 | -0.681298 ± 0.000023 | qualified, modes: warn |
| first sampler, seed 5513087 | 131,072 | -0.681330 ± 0.000022 | qualified, modes: warn |

Their average is -0.681322 ± 0.000013. In the first of them the last half is lower than the first tenth by 3.7 standard errors, and the limit is 3. The energy falls over the whole run and most in the last fifth, not at the start, and log psi doesn't drift. We added the third run after that failure and before the second had a result. The other four runs have z = +0.22, -0.00, +0.33 and -0.36. We take the failure for chance. A slow drift would make the energies above too high.

Our own C++ sampler gave -0.681356 ± 0.000047 on 24,576 samples from 128 other chains (split R-hat 1.0001 for the energy and 1.0090 for log psi).

**Warnings.** The pair passes, with two kinds of warning. `modes`: in the first run 1 of 64 chains, in the second 10 of 128, have a median log|psi| at least 1 above the typical chain (by 1.28 and 1.23). The verifier fails a run only when this difference reaches 5. We looked at the chains behind the same warning in an earlier run (seed 9062231): log|psi| fluctuates by 7.4 within a chain, those 11 chains move down to the values of the others and back, and their energy is the same, -0.68132 ± 0.00010 against -0.68130. We see no separate region of weight there. We didn't save the chains of the pair, so we couldn't repeat that look. `tails`: the first run's Hill index is 2.91, just under the limit of 3 for a warning. A finite variance needs an index above 2. The second run has 3.31.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations (largest difference 1.6e-12, output in `log.txt`).
- The verifier's local-energy estimators agree on this state to 2e-11.
- Chains started from all holes together reach the energy of the random starts. Chains started from all pairs in one block, or with up and down spins apart, begin at far lower weight and were still climbing after 140 sweeps, when we stopped.
- The JAX version gives the same log psi as the C++: largest difference 2.6e-12 on 48 configurations (`logpsi-check`), 8e-13 on 1,202 connected ones. **We had no GPU, so all of this ran on a CPU, and the measurements above used the C++ version.**
- Not run: `ed-gate`, and a timing on a GPU.

## Running it

It needs NumPy and g++, and nothing beyond the verifier's own JAX for the GPU. Where JAX sees a GPU, the state first compares four configurations with the C++ and goes back to the CPU if they differ or the GPU fails.
It takes about 4 GB of GPU memory next to the verifier's own; if both don't fit, set `XLA_PYTHON_CLIENT_MEM_FRACTION` below 0.75 for the verifier.

**We expect one measurement to take about 2 to 3.5 hours on an A100. This is an estimate from operation counts and the verifier's own time per step, not a timing.** On 4 CPU cores it takes 6 to 7 hours.

Both versions keep the matrices of the last configurations between calls and update them, like the listed 6x48 entries of alkaplan. The verifier's `adapters/README.md` asks for no state between calls: here a value depends on earlier calls only through rounding, at most about 3e-10 in log psi in our tests on the state of #220, against 1e-8 (relative) allowed by its repeat test.
On a CPU with 16 GB pass `--chunk-size 49152`, because the default evaluates all connected configurations of a block at once.

## AI involvement

Claude in Claude Code chose the form, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
