# Conditioned propagator backflow on Hubbard/rectangular-6x48_288_P_126_12_t12_0.25

Prepared by an AI system (Claude in Claude Code), not checked by a person.

**Energy -0.669985 ± 0.000030 per site**, from two full runs of the verifier with different seeds. The listed value is -0.6669 (Marino, Becca and Tocchio 2022, stripe λ = 12 state with Jastrow and backflow), so this is 0.0031 per site lower.

**State.** One determinant for both spins together, times a Jastrow factor: psi(x) = J(x) det[P_x B(x) E(x) Phi]. Phi holds the 252 occupied orbitals of a bond-centred stripe with its moments in the plane.
Here the charge period is 12 and the spin period is 24, with 36, 45, 45, 36 electrons at the momenta 0, 1, 2 and 3 (in units of 2 pi / 6) across the ladder, where a translation also flips the in-plane moment. E(x) and B(x) are local gates that depend on the configuration:

- E(x) multiplies each site by a field, mixes the two spins, and hops to the four neighbours. The field and the mixing are tables over the occupations of a site and its four neighbours. The hop strengths are a table over the occupations at both ends.
- B(x) hops up to four sites away. Its onsite and nearest-neighbour parts depend on the occupations at both ends.
- J has charge, spin and doublon-holon pair factors and one table over a site and its four neighbours.

Every table is shared by all sites. The next-neighbour hopping enters the Hamiltonian, the starting orbitals and the trained parameters; the gates have no diagonal term of their own.
The starting point is the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)). It is the same ansatz as our entries on 6x32, 6x48 and 6x64 at U = 8 (pull requests 178 to 180). It started from our trained 6x16 state at U = 8.

**Training.** Stochastic reconfiguration with the MARCH update on a CPU, first on 6x16, 6x20 or 6x24, then on this cell with about 2,000 samples per step. The tables were passed on from one t' to the next.

**Code.** `research/hubbard-backflow/` at the commit in `metadata.yaml`: `entry/wide/cbf_host_state.py` is the log psi for the verifier (double precision, compiled with g++ on first use; needs only numpy). `cbf.cpp` and `cbf.py` are the engine for training and sampling, `ttrain.py` the trainer, `restripe.py` the change of stripe and filling, `tmeasure.py` the measurement.
Code and checkpoint are Apache-2.0.

**Running the verifier.** It is a CPU host state, so a GPU doesn't help it. A full run takes about 1.5 to 2 hours on 2 CPU cores. If you set `--chunk-size`, please use 8192 or more: a configuration has about 1237 connected ones with t', and smaller chunks split them into tiny calls. NetKet 3.22.4 skips the burn-in that `score` asks for (verifier pull request 4), so without that fix the chains' warm-up ends up in the samples.

## Measurement

The verifier's `score` with its default sampler and budget, twice, with seeds 101037 and 101074: -0.669938 ± 0.000048 and -0.670016 ± 0.000039, combined with inverse-variance weights. Both runs qualify, and the verifier's `combine` calls them verified. Both have one warning, on heavy tails of the local energy (Hill index 2.44 and 2.58). We ran it through `entry/score_ck.py`, which puts back the burn-in that NetKet 3.22.4 skips, writes a restart file, and doesn't round configurations that are integers already. The sampler, the checks and the statistics are the verifier's.

Our own C++ sampler in single precision, from the saved state: 128 chains from random configurations, 200 sweeps of burn-in, 96 samples per chain two sweeps apart, a seed not used in training. R-hat 1.0035. The error bar comes from the spread of the chain means. It gives -0.670020 ± 0.000137.

## Checks

- `op_verify.py logpsi-check` passes on 48 configurations (no difference).
- The engine's local energies agree with the verifier's Hamiltonian, t' included, to 2e-13 on 3 configurations with every connected configuration.
- On 4x4 with 2+2 electrons and t' = -0.35, over all 14,400 configurations, the engine's amplitudes match a separately written determinant, its local energies match a separately built Hamiltonian, and its samples match the exact energy of the state.
- Not run: `ed-gate`.

## AI involvement

Claude in Claude Code added t' to the code, chose the stripes and fillings, trained the states and measured them. The account owner set the goal and the general direction.
