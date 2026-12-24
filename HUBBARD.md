# Hubbard: what to try next, ranked

Checked on 2026-12-23 against published papers, the leaderboard's data and other teams' open pull requests. Ranked by likely energy gain for the compute it takes. The items to claim are Q-10 to Q-13 in [BACKLOG.md](BACKLOG.md).

Everything here is the square-lattice Hubbard model with t = 1, U = 8, no t' and periodic boundaries, unless a line says otherwise. Energies are per site. **"Our estimate"** marks inference, not a measurement.

## Where the 8x48 cell stands

| Energy | State or method | Upper bound? | Source |
|---:|---|---|---|
| -0.6477 ± 0.0007 | Our stripe determinants with Jastrow and doublon-holon terms | yes, but the run failed its convergence checks | [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) |
| -0.6821 ± 0.0002 | Constrained-path AFQMC, charge period 6 | no | [Xu et al., Table II](https://arxiv.org/abs/2112.02187) |
| -0.6854 ± 0.0002 | same, charge period 8 | no | same |
| -0.6852 ± 0.0002 | same, charge period 12 | no | same |

We found no published upper bound for this cell. The closest one is the **6x48 cell at the same filling** (1/12 holes), which differs only in width:

| Energy on 6x48 | State or method | Upper bound? | Source |
|---:|---|---|---|
| -0.66615 ± 0.00004 | Uniform paired state, Jastrow and backflow | yes | [VarBench](https://doi.org/10.1126/science.adg9774) |
| -0.67269 ± 0.00003 | Stripe of period 8, Jastrow and backflow | yes | [VarBench code](https://github.com/varbench/methods/tree/main/scripts/Hubbard/rectangular-6x48_288_P_132_8/VMC-stripes) |
| -0.67303 ± 0.00004 | The same with every orbital freed, 140 optimisation steps | yes, entrant's own official-verifier run | [#30](https://github.com/quantum-many-body-leaderboard/open-problems/pull/30) |
| -0.67820 ± 0.00003 | Fixed-node projection of the period-8 state | not as an entry | VarBench |
| -0.6862 ± 0.0002 | Constrained-path AFQMC, charge period 8 | no | Xu et al. |

**What this says.** AFQMC moves by only 0.0008 between the two widths, so our state is about 0.025 worse than the same kind of state with backflow should be. Its stripe is not the problem: the orbitals in `state.npz` have charge period 12 and spin period 24, and AFQMC puts periods 8 and 12 level on this cell. What it lacks is backflow. On 4x16 at 1/8 holes, adding a neural backflow to a Slater-Jastrow state gained 0.024 ([Luo and Clark, Table III](https://arxiv.org/abs/1807.10770)).

## The limit that decides most of this: scoring time

The leaderboard scores an entry twice, with at most [4 GPU-hours per measurement](https://github.com/quantum-many-body-leaderboard/open-problems#scoring) and 131,072 samples. It also asks for log psi of earlier samples again and allows a change of 1e-8, so a network evaluated in single precision will probably fail.

| State | Measured on one H100 | Our estimate for 8x48 |
|---|---|---|
| Stripe with nearest-neighbour backflow | 1.3 to 1.4 h on 6x48 ([#30](https://github.com/quantum-many-body-leaderboard/open-problems/pull/30)) | about 3 h |
| The same with one Lanczos step | 2.3 to 2.4 h on 6x48 ([#28](https://github.com/quantum-many-body-leaderboard/open-problems/pull/28)) | about 5.5 h, over the limit |
| Large convolutional Pfaffian, double precision | 0.24 h on 8x8 ([#36](https://github.com/quantum-many-body-leaderboard/open-problems/pull/36)) | about 9 h, over the limit |

The estimates scale the number of amplitude evaluations and the cost of each with cell size. A better kernel would lower them.

**All of this work runs on CPU.** M keeps the GPU for other work (2026-12-23). The leaderboard's 4-hour limit per measurement still applies to anything we enter.

## Ranked for 8x48

| Rank | Idea | Published gain, and where | Tried here? | Expected on 8x48 (our estimate) | Compute | Fits |
|---:|---|---|---|---|---|---|
| 1 | **Backflow and freed orbitals on the stripe state** (Q-10). Each orbital mixes in its neighbours' orbitals when doublons and holons sit next to each other. | Same filling, 6x48: -0.6727 to -0.6730, against our -0.6477 without backflow on 8x48 | No | -0.672 to -0.674, a gain of about 0.025 | Measured on 4 CPU cores: about 180 samples a second for 8x48, own sampler | CPU |
| 2 | **Propagator backflow** (Q-11). The interaction is replaced by a local field read off the configuration, so the orbitals are propagated through that field. One determinant, under 1,800 parameters. | 1/8 holes, below Jastrow-backflow by 0.0026 (6x16) and 0.0021 (16x16) with only the onsite field, and by 0.0055 and 0.0049 with a small shared network | No, and no entry uses it | A further 0.002 to 0.005 | Similar to rank 1 with the onsite field, several times more with the network | CPU with the onsite field only |
| 3 | **Two-body response inside the determinant** (N-04, [log](log/2026-12-23-N-04-CLAUDE.md)). It replaces the sum over spin orders, which gives nothing: all of #118's gain is its refit. | 6x16, 1/8 holes: -0.759349(26) by our verifier runs, against -0.757770(27) for [#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118), the leaderboard's record. On 6x32 a first untrained fit gains 0.0023 | Yes, on 6x16 | 0.001 to 0.002, since the gain per site shrinks with length | About 10 times the propagator state's cost per energy, before tuning | CPU |
| 4 | **One Lanczos step** (O-39, N-05). | 0.0008 on 6x48 at 1/6 holes on a state like rank 1; 0.0024 on 4x16; 0.0039 to 0.0046 on 8-wide cells, from a weaker start | On t-J and tiny Hubbard clusters | 0.001 to 0.003 | Over the scoring limit unless the kernel is about 1.5 times faster | CPU, after rank 1 |
| 5 | **Single-layer convolutional backflow (SCALE)** | 16x16: -0.7529, no better than propagator backflow's -0.7537 | No | Same as rank 2 at best | 20,000 to 50,000 steps | Poor value |
| 6 | **Large networks started from public weights** | 16x16: -0.7569 to -0.7589 without symmetry sums, up to 0.010 below Jastrow-backflow | No | Largest gain on paper | Scoring about twice over the limit; training needs a GPU for days to weeks | Parked |

## Other Hubbard cells worth more per hour

- **6x32 and 6x64 at 1/8 holes (Q-12).** The values to beat, -0.7483 and -0.7482, are 2022 Jastrow-backflow states. On 6x16 the same family gave -0.7486 and has since been beaten by 0.0055 and 0.0092. We found no open entry on either cell. The code from ranks 1 and 2 covers both.
- **8x24 and 8x32 at 1/8 holes (Q-13). Parked: needs a GPU.** The values to beat are -0.7546 and -0.7547. Public states of the same kind reach -0.7569 to -0.7577 on 16x16 without symmetry sums. #36 shows the route: it started from public 16x16 weights and beat the 8x8 value after 588 steps. Our scoring estimate is about 2 h for 8x24 and 4 h for 8x32.
- **19 more 6-wide cells at U = 12 with t'** also hold 2022 Jastrow-backflow values, with no open entry. They come after Q-12.
- **4x16 cylinders at U = 2 (N-06)** are the one small-CPU idea, and a long shot. The DMRG values there have large leftover variance (0.12 to 0.31).

## Can't be entered

- **AFQMC and fixed-node energies** are projections, not states, so the leaderboard lists them as reference values only.
- **Variational auxiliary-field states** hold many of the 16x16 records, but the verifier needs log psi for a given configuration and these states only give it as a noisy average.
- **DMRG on the 8x48 torus** would need far too large a bond dimension. That is our judgement, not a tested limit.

## Key formulas

- [Nearest-neighbour backflow](library/formulas/nearest-neighbour-backflow-hubbard.md), for rank 1
- [Propagator backflow](library/formulas/propagator-backflow.md), for rank 2
- One Lanczos step: `psi_1(x) = psi(x) (1 + alpha E_loc(x))`, with alpha fitted

## Papers behind this page

Each paper has a file in [library/papers/](library/papers/), with the cells it covers, its main result and what to watch out for. [library/INDEX.md](library/INDEX.md) lists them all.

## Public code

| Code | Use | Licence |
|---|---|---|
| [varbench/methods](https://github.com/varbench/methods) | Reference values and parameters for rank 1 | Apache-2.0 |
| [alkaplan/qmbl-hubbard-6x48](https://github.com/alkaplan/qmbl-hubbard-6x48) | A 6x48 state at our filling to check a new kernel against | Apache-2.0 |
| [scidis-discoveries](https://github.com/OleSpjeldnas/scidis-discoveries) | Rank 3 | MIT |
| [NeuralHubbard](https://github.com/ChenAo-Phys/NeuralHubbard), [neural_gpeps](https://github.com/Chi-RZ/neural_gpeps) | Trained 16x16 weights for Q-13 | MIT |
| [LaQX](https://github.com/bytedance/laqx) | SCALE and ACE code, no weights found | MIT |

The propagator backflow paper names no public code. If an entry starts from someone else's weights, the leaderboard asks you to name them.

## Limits of this check

- Most paper facts were read by an AI reader working from the full text. We checked the Xu, Liu and Zhang, Marino, and Liang tables against the text ourselves. **Open the source before you rely on a number.**
- Not read: "Toward the thermodynamic limit with twist-conditioned neural network backflow" ([2612.27931](https://arxiv.org/abs/2612.27931)), because the page wouldn't load.
- Pull requests were read from their files up to #164. Their comments, and whether each is open or closed, weren't checked. All energies from open entries are the entrants' own runs.
- Nobody has published the rank 1 or rank 2 states at 1/12 holes on an 8-wide cell. That is what makes the 8x48 numbers estimates.
