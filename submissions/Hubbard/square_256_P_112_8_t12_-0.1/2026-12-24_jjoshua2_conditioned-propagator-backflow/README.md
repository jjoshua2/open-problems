# Conditioned propagator backflow on Hubbard/square_256_P_112_8_t12_-0.1

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.740949 ± 0.000113 per site, from a run of the verifier's `score` with a reduced budget of 16,384 samples. **The full 131,072-sample `score` has not been run** (about 2 hours on our 4-core CPU).
The lowest listed value is -0.73700 ± 0.00010 (variational Monte Carlo, hidden-fermion Pfaffian state).

**Order.** The state has stripes 8 sites apart with one hole per site along each, 14 electrons at every momentum along the stripes. We compared simple mean-field orbitals of three orders under the same local tables on this cell, without training (48 chains, 384 samples each, own sampling):

| order | energy per site |
|---|---|
| **stripes 8 apart** | **-0.7407(8)** |
| stripes 4 apart | -0.7371(9) |
| uniform antiferromagnet | -0.7305(8) |

On 16 rows only spacings 8 and 4 fit the reversal of the moments from stripe to stripe. The spacing of 16/3 that we found best at t' = -0.2 on longer cells does not fit here, so a lower order may be missing. A d-wave pairing field added to a globally filled version of this state gave -0.7378(6), no gain.

**State.** One determinant for both spins together, times a Jastrow factor: psi(x) = J(x) det[P_x B(x) E(x) Phi]. Phi holds the occupied orbitals of a one-body Hamiltonian with 216 parameters and moments in the plane. E(x) and B(x) are local gates that depend on the configuration:

- E(x) multiplies each site by a field, mixes the two spins, and hops to the four neighbours. The field and the mixing are tables over the occupations of a site and its four neighbours. The hop strengths are a table over the occupations at both ends.
- B(x) hops up to four sites away. Its onsite and nearest-neighbour parts depend on the occupations at both ends.
- J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours.

Every table is shared by all sites. The starting point is the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)). No other entry's checkpoint was used.

**Training.** Stochastic reconfiguration with the MARCH update on a CPU: 70 steps on 8x16 at t' = -0.1 with 6,144 samples each, from tables trained at t' = -0.2 on 8x32, then 4 steps with 4,096 samples on this cell. The step on this cell changed the energy by less than its error.

**Code.** `research/hubbard-backflow/` at the commit in `metadata.yaml`. `entry/wide/cbf_host_state.py` is the log psi for the verifier: a `python:` state that compiles `cbf_host.cpp` with g++ on first use, in double precision. `partial.py` makes the starting states, `ttrain.py --onebody` trains them and `carry.py` moves them to a larger cell. Code and checkpoint are Apache-2.0.

## To run it

    python op_verify.py score --instance-file instance.json --state python:cbf_host_state.py:build --params state.npz --seed 1 --chunk-size 8192 --host-chunk 65536

It needs g++ and numpy's wheel, whose OpenBLAS it links. If the state's folder is read-only, it compiles into a temporary folder or `$QMBL_BUILD_DIR`. Use a `--chunk-size` in the thousands.

## Checks

- `op_verify.py score` (verifier v1.14.3), seed 1, `--min-samples 16384`: E/site -0.740949 ± 0.000113, qualified True, status warn. Three gates warn: R-hat 1.0101, heavy tails (Hill index 2.57) and modes. All others pass, and so do its checks of our local energies (largest difference 8.5e-13) and of repeated answers.
- This verifier version skips the burn-in sweeps of a lattice score with NetKet 3.22.4 ([verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4)), so the first few of the 256 sweeps per chain are not equilibrated.
- Independent of the verifier, our own C++ sampler gives -0.741359 ± 0.000191 (128 chains from random starts, 4,096 samples), 1.9 standard errors lower.
- `entry/wide/test_host.py` compares the state the verifier runs with the training engine on random, Markov-chain and connected configurations: largest relative difference 6e-12.
- Not run: the full-budget `score`, `score --second` and `ed-gate`.

## AI involvement

Claude Opus 5.6 in Claude Code chose the order and the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
