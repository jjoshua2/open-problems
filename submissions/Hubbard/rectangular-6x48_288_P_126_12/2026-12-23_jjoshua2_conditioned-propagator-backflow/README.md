# Conditioned propagator backflow with a two-body response on Hubbard/rectangular-6x48_288_P_126_12

Prepared by an AI system (Claude in Claude Code), not checked by a person.

**Energy -0.634373 ± 0.000019 per site**, from two full runs of the verifier with different seeds. The best verified entry is -0.62668 (pull request 31), so this is 0.0077 per site lower. The listed fixed-node GFMC energy is -0.63217; this is 0.0022 below it, with a variational state.

**Updated 2026-12-24.** This state replaces the first one (-0.631560 ± 0.000105), which had no response and was not trained on this lattice.

**State.** psi(x) = J(x) det[R(x) Phi] (c0 + sum_k c_k f_k(x)), with R(x) = P_x B(x) E(x).

The first part is one determinant for both spins together, times a Jastrow factor. Phi holds the 252 occupied orbitals of a bond-centred stripe with its moments in the plane: charge period 8, spin period 16, and 42, 42, 42, 42 electrons at the momenta 0, 1, 2 and 3 (in units of 2 pi / 6) across the ladder, where a translation also flips the in-plane moment. E(x) and B(x) are local gates that depend on the configuration:

- E(x) multiplies each site by a field, mixes the two spins, and hops to the four neighbours. The field and the mixing are tables over the occupations of a site and its four neighbours. The hop strengths are a table over the occupations at both ends.
- B(x) hops up to four sites away. Its onsite and nearest-neighbour parts depend on the occupations at both ends.
- J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours.

The bracket is a linear response. Each f_k is a sum over sites and nearest-neighbour bonds of a two-electron operator placed inside the determinant: density and spin correlations, hops next to a spectator electron, pair hops, and the one-electron terms. The operators are smoothed by the free band over an imaginary time of 0.4. With G(b, a) = [b Phi (R Phi)^-1 R g](b, a), where g and b are the two smoothing matrices, every f_k is a Wick product of entries of G. The coefficients are 587 numbers that depend on the occupations of the two sites and on the place in the stripe. The bracket can move the zeros of the determinant, which a Jastrow factor can't.

Where the determinant vanishes to rounding (an entry of G above 1e7), psi is defined as zero.

The determinant part starts from the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)) and is the ansatz of our entries at U = 8 (pull requests 178 to 180), with t' added. A linear response of this kind was first used here in pull request 118 (scidis); the smoothed local operators are those of our 6x16 entry (pull request 225).

**Training.** First the determinant alone, then all numbers together by stochastic reconfiguration on a CPU, about 2,000 samples per step. For t' = -0.5 the response was found on 6x16, where the same stripe fits, and then trained on 6x48. The other cells were trained one after another on their own lattice, each starting from what the training had changed at a neighbouring t'. The first cells with charge periods 8 and 12 started from a response trained at t' = -0.1, times one number.

**Code.** `research/hubbard-backflow/` at the commit in `metadata.yaml`: `entry/wide/rbf_host_state.py` is the log psi for the verifier (double precision, compiled with g++ on first use; needs only numpy). `cbf.cpp` and `rbf.cpp` are the engine, `rtrain.py` the trainer, `rmeas.py` the measurement, `test_rbf.py` and `test_rgrad.py` the tests.
Code and checkpoint are Apache-2.0.

**Running the verifier.** It is a CPU host state, so a GPU doesn't help it. The two runs of `score` took 2.8 and 2.4 hours here, on 4 cores. If you set `--chunk-size`, please use 8192 or more: a configuration has about 657 connected ones, and smaller chunks split them into tiny calls. NetKet 3.22.4 skips the burn-in that `score` asks for (verifier pull request 4), so without that fix the chains' warm-up ends up in the samples.

## Measurement

The verifier's `score` with its default sampler and budget, twice, with seeds 250101 and 257878: -0.634371 ± 0.000027 and -0.634374 ± 0.000027, 0.1 combined error bars apart, combined with inverse-variance weights. Both runs qualify, and the verifier's `combine` calls them verified. Every gate passes in the first run; the second has one warning, on heavy tails of the local energy (Hill index 2.95). We ran it through a wrapper that puts back the burn-in which NetKet 3.22.4 skips, writes a restart file, and doesn't round configurations that are integers already. The sampler, the checks and the statistics are the verifier's.

Our own C++ sampler, chains in double precision, from the saved state: 256 chains from random configurations, 24 sweeps of the determinant alone and 24 of the full state as burn-in, 20 samples per chain two sweeps apart, a seed not used in training. R-hat 1.0009. The error bar comes from the spread of the chain means. It gives -0.634464 ± 0.000125. An earlier run with another seed gives -0.634494 ± 0.000228 from 2,048 samples, 0.1 combined error bars away.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations (no difference).
- The engine's local energies agree with the verifier's Hamiltonian, t' included, to 6e-13 on 3 configurations with every connected configuration.
- On 4x4 with 2+2 electrons and t' = -0.35, over all 14,400 configurations, the two-electron operators match operators inserted into a separately written determinant, the local energies match a separately built Hamiltonian, and the samples follow the exact distribution of the state.
- Not run: `score --second` and `ed-gate`.

## AI involvement

Claude in Claude Code wrote the code for the response with t', chose the stripes and fillings, trained the states and measured them. The account owner set the goal and the general direction.
