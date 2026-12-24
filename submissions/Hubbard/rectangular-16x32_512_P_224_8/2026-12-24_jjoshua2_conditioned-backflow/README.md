# Conditioned propagator backflow on Hubbard/rectangular-16x32_512_P_224_8

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.754273 ± 0.000066 per site, from a run of the verifier's `score` with a reduced budget of 16,384 samples. **The full 131,072-sample `score` has not been run**: it would take about 6.5 hours on our 4-core CPU.
The listed variational value is -0.7507 (convolutional backflow, no error bar given); the listed fixed-node projected value from the same paper is -0.7547.

**State.** One determinant for both spins together, times a Jastrow factor: psi(x) = J(x) det[P_x B(x) E(x) Phi]. Phi holds the occupied orbitals of a bond-centred stripe
(charge period 8, spin period 16) with its moments in the plane. E(x) and B(x) are local gates that depend on the configuration:

- E(x) multiplies each site by a field, mixes the two spins, and hops to the four neighbours. The field and the mixing are tables over the occupations of a site and its four neighbours. The hop strengths are a table over the occupations at both ends.
- B(x) hops up to four sites away. Its onsite and nearest-neighbour parts depend on the occupations at both ends.
- J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours.

Every table is shared by all sites. The starting point is the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)), which is this state with an onsite field
and without the mixing, the conditioned hops and the occupation dependence of B. No other entry's checkpoint was used.

**Orbitals.** Phi is tied to a one-body Hamiltonian with 216 parameters that carry over between cells. The stripe is insulating, with 14 electrons per 16 rows at every momentum along x, so the
Hamiltonian is filled at each momentum separately. Filled by energy over all momenta, it puts the wrong number of electrons in some of them on a cell 16 sites across.

**Training.** Stochastic reconfiguration with the MARCH update on a CPU: the local tables on 6x16, 6x32 and 16x16, then 17 steps on this cell with 2,048 samples each for the orbitals, pair factors and hop strengths, with the tables held fixed.

**Code.** `research/hubbard-backflow/` at the commit in `metadata.yaml`. `entry/wide/cbf_host_state.py` is the log psi for the verifier: a `python:` state that compiles `cbf_host.cpp` with g++ on first use, in double precision.
It keeps the matrices of a nearby configuration and evaluates the next one as a small determinant. `cbf.cpp` and `cbf.py` are the engine used for training, `ttrain.py --onebody` the trainer, `widen.py` and `carry.py` the step to a wider cell.
Code and checkpoint are Apache-2.0.

## To run it

    python op_verify.py score --instance-file instance.json --state python:cbf_host_state.py:build --params state.npz --seed 1 --chunk-size 8192 --host-chunk 65536

It needs g++ and numpy's wheel, whose OpenBLAS it links. If the state's folder is read-only, it compiles into a temporary folder or `$QMBL_BUILD_DIR`. Use a `--chunk-size` in the thousands: the time per block was about 6 minutes for 2,048 samples on 4 cores.

## Checks

- `op_verify.py score` (verifier v1.14.3), seed 1, `--min-samples 16384`: E/site -0.754273 ± 0.000066, qualified, status warn. Two gates warn: R-hat 1.0118 (from log|psi|; the energy's own is 1.0007) and modes. All others pass, and so do its checks of our local energies (largest difference 1.4e-12) and of repeated answers.
- On this verifier version the burn-in of a lattice score seems to be skipped: the state got too few calls for 256 sweeps, and `MCState.sample` ignores `n_discard_per_chain` when the state was built with 0. Here that should raise the energy by about 0.0001 at 16,384 samples: from random configurations our own sampler reaches the plateau within about five sweeps.
- Independent of the verifier, the last ten training steps average -0.75428 (our own C++ sampler, 2,048 samples each).
- `op_verify.py logpsi-check` passes on 32 configurations sampled from this state, against the C++ engine.
- The host state agrees with the engine to 1e-10 in psi from scratch, along Markov chains and on connected configurations (`entry/wide/test_host.py`, run on 8x16 and 16x16).
- On 4x4 with 2+2 electrons, over all 14,400 configurations, the engine's amplitudes match a separately written determinant, its local energies match a separately built Hamiltonian, and its samples match the exact energy of the state.
- Not run: the full-budget `score`, `score --second` and `ed-gate`.

## AI involvement

Claude Opus 5.6 in Claude Code chose the added terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
