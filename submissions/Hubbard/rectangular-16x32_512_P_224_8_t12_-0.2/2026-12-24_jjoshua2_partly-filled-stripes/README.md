# Conditioned propagator backflow with partly filled stripes on Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.739288 ± 0.000075 per site, from a run of the verifier's `score` with a reduced budget of 16,384 samples. **The full 131,072-sample `score` has not been run**: it would take about 6.5 hours on our 4-core CPU.
The listed variational value is -0.7371 (convolutional backflow, half-filled stripes 4 sites apart, no error bar given); the listed fixed-node projected value from the same paper is -0.7406.

**Order.** The state has stripes 16/3 sites apart: six in the 32 rows, each with two thirds of a hole per site along it. We compared simple mean-field orbitals of several orders under the same local tables, on 8x32 and without training (64 chains, own sampling, error bars 0.0005 to 0.0006):

| order | holes per stripe site | lowest energy per site found |
|---|---|---|
| stripes 8 apart | 1 | -0.7349 |
| **stripes 16/3 apart** | 2/3 | **-0.7383** (ten of the fifteen settings tried are below -0.7355) |
| stripes 4 apart | 1/2 | -0.7330 |
| uniform antiferromagnet | | -0.7307 |

Fewer settings were tried for the other orders than for 16/3. The insulating stripe that is best without the diagonal hop, 14 electrons per 16 rows at every momentum along the stripes, stays near -0.728 on 16x16 after 13 training steps. The number of electrons at each momentum is what training cannot change; here it comes from filling the mean field by energy.

**State.** One determinant for both spins together, times a Jastrow factor: psi(x) = J(x) det[P_x B(x) E(x) Phi]. Phi holds the occupied orbitals of a one-body Hamiltonian with 432 parameters and moments in the plane. E(x) and B(x) are local gates that depend on the configuration:

- E(x) multiplies each site by a field, mixes the two spins, and hops to the four neighbours. The field and the mixing are tables over the occupations of a site and its four neighbours. The hop strengths are a table over the occupations at both ends.
- B(x) hops up to four sites away. Its onsite and nearest-neighbour parts depend on the occupations at both ends.
- J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours.

Every table is shared by all sites. The starting point is the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)). No other entry's checkpoint was used.

**Training.** Stochastic reconfiguration with the MARCH update on a CPU: 40 steps on 8x32 at t' = -0.2 with 8,192 samples each, from tables trained at smaller cells. **Nothing was trained on this cell**: the one-body Hamiltonian is filled by energy on 16x32 and the tables are unchanged. Seven further steps on this cell gave no gain and were dropped.

**Code.** `research/hubbard-backflow/` at the commit in `metadata.yaml`. `entry/wide/cbf_host_state.py` is the log psi for the verifier: a `python:` state that compiles `cbf_host.cpp` with g++ on first use, in double precision. `partial.py` makes the starting states, `ttrain.py --onebody --counts global` trains them and `carry.py` moves them to a wider cell. Code and checkpoint are Apache-2.0.

## To run it

    python op_verify.py score --instance-file instance.json --state python:cbf_host_state.py:build --params state.npz --seed 1 --chunk-size 8192 --host-chunk 65536

It needs g++ and numpy's wheel, whose OpenBLAS it links. If the state's folder is read-only, it compiles into a temporary folder or `$QMBL_BUILD_DIR`. Use a `--chunk-size` in the thousands.

## Checks

- `op_verify.py score` (verifier v1.14.3), seed 1, `--min-samples 16384`: E/site -0.739288 ± 0.000075, qualified, status warn. Two gates warn: R-hat 1.0124 and modes. All others pass, and so do its checks of our local energies (largest difference 1.8e-12) and of repeated answers.
- This verifier version skips the burn-in sweeps of a lattice score with NetKet 3.22.4 ([verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4)), so the first few of the 256 sweeps per chain are not equilibrated. Its thermalisation gate passes.
- Independent of the verifier, our own C++ sampler gives -0.73998 ± 0.00030 (768 samples) and -0.73939 ± 0.00017 (2,560 samples) for this state.
- `op_verify.py logpsi-check` passes on 16 configurations sampled from this state, against the C++ engine.
- Not run: the full-budget `score`, `score --second` and `ed-gate`.

## AI involvement

Claude Opus 5.6 in Claude Code chose the added terms and the order, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
