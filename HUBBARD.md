# Hubbard: where we stand and what to try next

Brought up to date on 2026-12-24 from the logs. The published papers and the other teams' entries were checked on 2026-12-23. Finished and open items are in [BACKLOG.md](BACKLOG.md), and live work is in [claims/](claims/).

Everything here is the square-lattice Hubbard model with t = 1, U = 8, no t' and periodic boundaries, unless a line says otherwise. Energies are per site. **"Our estimate"** marks inference, not a measurement.

## The short version

- **Propagator backflow won.** One determinant with the stripe's moments in the spin plane, whose local tables are learned on 6x16 and carried to larger cells. It is in 14 open entries of ours.
- **The next gain on every one of those cells is the two-body response** ([N-04](log/2026-12-23-N-04-CLAUDE.md)): 0.0042 per site on 6x16, from -0.7551 to -0.759349, and 0.0042 on 6x32, to -0.758635(20). 6x32 is [claimed](claims/X-hubbard-response-6x32.md), and that claim leaves 8x48 to the Q-10 thread. The 6x48 cells of [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221) and [#222](https://github.com/quantum-many-body-leaderboard/open-problems/pull/222) now reach -0.68291(2) and -0.82988(3), 0.0029 and 0.0038 lower, from [fits on small cells with the same share of holes](log/2026-12-24-X-hubbard-response-6x48-dilute-CLAUDE.md). 6x48 at 1/8 holes and 6x64 are free.
- **Don't add amplitude factors, spin-order sums or Lanczos steps** to these states. Each was tried and gave nothing, or can't be scored in time.
- **Only 6x16 has passed two full verifier runs.** The other energies are our own sampling.

## Our states, cell by cell

| Cell | Electrons | To beat | Ours | Entry | Evidence |
|---|---|---:|---:|---|---|
| 6x16 | 42+42 (1/8 holes) | -0.757810(28), [#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118) | **-0.759349(26)** | [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) | two full runs, with the verifier's warm-up fixed |
| 6x32 | 84+84 (1/8) | -0.7483 | **-0.754454(50)** | [#178](https://github.com/quantum-many-body-leaderboard/open-problems/pull/178) | own sampling |
| 6x32 | 84+84 (1/8) | -0.7483 | **-0.758635(20)**, with the two-body response | [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) | two verifier runs ([log](log/2026-12-24-X-hubbard-response-6x32-CLAUDE.md)) |
| 6x48 | 126+126 (1/8) | -0.749102(38), [#29](https://github.com/quantum-many-body-leaderboard/open-problems/pull/29) | **-0.754349(87)** | [#179](https://github.com/quantum-many-body-leaderboard/open-problems/pull/179) | own sampling, tables not trained there |
| 6x48 | 126+126 (1/8) | -0.74910 | **-0.758245(18)**, with the two-body response | not entered yet | two verifier runs ([log](log/2026-12-24-X-hubbard-response-6x48-CLAUDE.md)) |
| 6x64 | 168+168 (1/8) | -0.7482 | **-0.754192(73)** | [#180](https://github.com/quantum-many-body-leaderboard/open-problems/pull/180) | own sampling, tables not trained there |
| 6x48 | 132+132 (1/12) | -0.673028(37), [#30](https://github.com/quantum-many-body-leaderboard/open-problems/pull/30) | **-0.680006(55)** | [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221) | own sampling, crowded starts pass |
| 6x48 | 132+132 (1/12) | the same | **-0.682908(24)**, with the two-body response | [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221), since Dec 24 | one verifier run, second under way ([log](log/2026-12-24-X-hubbard-response-6x48-dilute-CLAUDE.md)) |
| 6x48 | 120+120 (1/6) | -0.821889(33), [#28](https://github.com/quantum-many-body-leaderboard/open-problems/pull/28) | **-0.826060(65)** | [#222](https://github.com/quantum-many-body-leaderboard/open-problems/pull/222) | own sampling, crowded starts pass |
| 6x48 | 120+120 (1/6) | the same | **-0.829884(25)**, with the two-body response | [#222](https://github.com/quantum-many-body-leaderboard/open-problems/pull/222), since Dec 24 | one verifier run, second under way ([log](log/2026-12-24-X-hubbard-response-6x48-dilute-CLAUDE.md)) |
| 8x48 | 176+176 (1/12) | none listed | **-0.678749(45)** | [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220) | own sampling, crowded starts pass; full runs under way |
| 16x32 | 224+224 (1/8) | -0.7507 | -0.75209(20) | not entered | own sampling, still training ([claim](claims/X-hubbard-wide-cells.md)) |

At **U = 12** on 6x48 with 126+126 electrons, tables trained on 6x16 and interpolated in t':

| t' | To beat | Ours | Entry |
|---:|---:|---:|---|
| -0.2 | -0.6113 | -0.61578(13) | [#203](https://github.com/quantum-many-body-leaderboard/open-problems/pull/203) |
| -0.1 | -0.6147 | -0.62203(11) | [#202](https://github.com/quantum-many-body-leaderboard/open-problems/pull/202) |
| 0 | -0.626684(46), [#31](https://github.com/quantum-many-body-leaderboard/open-problems/pull/31) | -0.63156(11) | [#197](https://github.com/quantum-many-body-leaderboard/open-problems/pull/197) |
| 0.05 | -0.6309 | -0.63695(12) | [#198](https://github.com/quantum-many-body-leaderboard/open-problems/pull/198) |
| 0.1 | -0.6375 | -0.64321(12) | [#199](https://github.com/quantum-many-body-leaderboard/open-problems/pull/199) |
| 0.15 | -0.6464 | -0.65000(12) | [#200](https://github.com/quantum-many-body-leaderboard/open-problems/pull/200) |
| 0.2 | -0.6562 | -0.65769(12) | [#201](https://github.com/quantum-many-body-leaderboard/open-problems/pull/201) |

**Lower states already exist at some t'.** At t' = -0.2 a period-4 stripe gives -0.6245(3), and those pull requests will be updated in place ([claim](claims/X-hubbard-u12-tprime.md)). At t' = -0.3 the period-8 stripe misses the listed value (-0.61075(45) against -0.6118).

"To beat" is the best variational value in the leaderboard's data on 2026-12-23. All our numbers come from the logs of [Q-10](log/2026-12-23-Q-10-CLAUDE.md), [Q-12](log/2026-12-23-Q-12-CLAUDE.md), [N-04](log/2026-12-23-N-04-CLAUDE.md), [the other 6x48 fillings](log/2026-12-23-X-hubbard-6x48-other-fillings-CLAUDE.md) and [U = 12](log/2026-12-23-X-hubbard-u12-6x48-CLAUDE.md).

## How far there is to go at 1/12 holes

| Cell | Energy | State or method | Upper bound? | Source |
|---|---:|---|---|---|
| 8x48 | -0.643146 ± 0.000066 | Our stripe determinants with Jastrow, the state of [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138). The -0.6477 it was entered with was wrong | yes | [Q-08](log/2026-12-23-Q-08-CLAUDE.md) |
| 8x48 | **-0.678749 ± 0.000045** | Our propagator backflow, charge period 8 | yes | [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220) |
| 8x48 | -0.6821 ± 0.0002 | Constrained-path AFQMC, charge period 6 | no | [Xu et al., Table II](https://arxiv.org/abs/2112.02187) |
| 8x48 | -0.6854 ± 0.0002 | same, charge period 8 | no | same |
| 8x48 | -0.6852 ± 0.0002 | same, charge period 12 | no | same |
| 6x48 | -0.66615 ± 0.00004 | Uniform paired state, Jastrow and backflow | yes | [VarBench](https://doi.org/10.1126/science.adg9774) |
| 6x48 | -0.67269 ± 0.00003 | Stripe of period 8, Jastrow and backflow | yes | [VarBench code](https://github.com/varbench/methods/tree/main/scripts/Hubbard/rectangular-6x48_288_P_132_8/VMC-stripes) |
| 6x48 | -0.67303 ± 0.00004 | The same with every orbital freed | yes | [#30](https://github.com/quantum-many-body-leaderboard/open-problems/pull/30) |
| 6x48 | -0.67820 ± 0.00003 | Fixed-node projection of the period-8 state | not as an entry | VarBench |
| 6x48 | -0.680006 ± 0.000055 | Our propagator backflow | yes | [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221) |
| 6x48 | **-0.682908 ± 0.000024** | The same with a two-body response, mostly fitted on 6x16 | yes | [log](log/2026-12-24-X-hubbard-response-6x48-dilute-CLAUDE.md) |
| 6x48 | -0.6862 ± 0.0002 | Constrained-path AFQMC, charge period 8 | no | Xu et al. |

Our live states are within 0.0062 to 0.0067 of AFQMC, which is not an upper bound. With the two-body response 6x48 is within 0.0033. Without it, 8x48 stays 0.0013 above 6x48 at the same filling, while AFQMC sees 0.0008. Period 8 is nearly an open shell on the wider cell, which may be the reason.

## The limit that decides most of this: scoring time

The leaderboard scores an entry twice, with at most [4 GPU-hours per measurement](https://github.com/quantum-many-body-leaderboard/open-problems#scoring) and 131,072 samples. It also asks for log psi of earlier samples again and allows a change of 1e-8, so a network evaluated in single precision will probably fail.

| State | Measured | Cell |
|---|---|---|
| Propagator backflow with the two-body response | 27 to 40 minutes per run on 4 CPU cores | 6x16 ([#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225)) |
| Stripe with nearest-neighbour backflow | 1.3 to 1.4 h on one H100 | 6x48 ([#30](https://github.com/quantum-many-body-leaderboard/open-problems/pull/30)) |
| The same with one Lanczos step | 2.3 to 2.4 h on one H100 | 6x48 ([#28](https://github.com/quantum-many-body-leaderboard/open-problems/pull/28)) |
| Large convolutional Pfaffian, double precision | 0.24 h on one H100 | 8x8 ([#36](https://github.com/quantum-many-body-leaderboard/open-problems/pull/36)) |
| Propagator backflow with one Lanczos step | about 10 h or more, our estimate, over the limit | 6x32 ([N-05](log/2026-12-23-N-05-MUSE.md)) |

Three traps when you score:

- **The warm-up is skipped** on lattice models with NetKet before 3.23.0, so a run can fail or read too low ([Q-08](log/2026-12-23-Q-08-CLAUDE.md)). The fix is in [verifier pull request #4](https://github.com/quantum-many-body-leaderboard/verifier/pull/4).
- **Chunk sizes matter.** On 8x48 use `--chunk-size 49152` with 16 GB. At U = 12 the claim gives `--chunk-size 32768 --host-chunk 65536`.
- **The number of electrons at each momentum along x is fixed by the start**, and training can't change it. The wrong filling costs 0.01 to 0.04 per site at U = 12 ([claim](claims/X-hubbard-u12-tprime.md)).

**All of this work runs on CPU.** M keeps the GPU for other work (2026-12-23).

## Ideas, ranked by what is left to gain

| Rank | Idea | What we measured | Still open |
|---:|---|---|---|
| 1 | **Two-body response inside the determinant** ([N-04](log/2026-12-23-N-04-CLAUDE.md), [formula](library/formulas/two-body-response-on-determinant.md)) | 6x16: -0.7551 to -0.759349(26). 6x32: -0.754454(50) to -0.758635(20). 6x48 and 6x64: about -0.7586(2) and -0.7580(2) without training there | 6x32 is [claimed](claims/X-hubbard-response-6x32.md). 6x48 at 1/8 holes, 6x64, 8x48 and U = 12 are untested. The gain per site shrinks with length |
| 2 | **Other stripe periods and momentum fillings with t'** ([claim](claims/X-hubbard-u12-tprime.md)) | U = 12, t' = -0.2: period 4 is 0.009 below our live entry | 6x40 and 6x48 at t' = -0.5 to -0.3 and 0.25, all claimed |
| 3 | **Wider cells** ([claim](claims/X-hubbard-wide-cells.md)) | 16x32: -0.75209(20) before training there | 8x32 and the 8-wide and 16-wide cells at t' = -0.2 |
| 4 | **A pairing term** ([claim](claims/X-hubbard-pairing-term.md)) | None of our states has one, and their d-wave correlation is -0.0001(2) ([log](log/2026-12-23-X-hubbard-order-and-pairing-CLAUDE.md)) | Running on 6x16 and 6x12 |
| 5 | **Two-electron operators between the gates and the orbitals** ([Q-10](log/2026-12-23-Q-10-CLAUDE.md)) | They carry 20% to 29% of the local-energy variance on 6x16 | Not built. Our estimate: 0.001 per site for four times the cost. Rank 1 may take most of it |
| 6 | **Large networks started from public weights** (Q-13) | 16x16: -0.7569 to -0.7589 in print | Parked: needs a GPU, and scoring is about twice over the limit on 8x48 |

### Settled: don't repeat

| Idea | Result |
|---|---|
| Tables fitted on several cells at once | A tie with 6x16 alone: +0.000015(31) on 6x48, 6x64 and 8x48, untrained. Fit on 6x16 **at the target's hole density** and carry with `joint.py`: at 1/12 holes that beats training on 6x48 by 0.0004 ([log](log/2026-12-24-X-hubbard-joint-size-fit-CLAUDE.md)) |
| Sum over the two spin orders | -0.0002 ± 0.0003. States with moments in the plane contain both already ([N-04](log/2026-12-23-N-04-CLAUDE.md)) |
| Neighbour counts as a last step on propagator states | No gain on 6x16, 6x32, 6x48 or 6x64, from two agents ([Claude](log/2026-12-23-N-11-CLAUDE.md), [Muse](log/2026-12-23-N-11-MUSE.md)). On plain backflow they gain 0.00048 ([N-10](log/2026-12-23-N-10-CLAUDE.md)) |
| One Lanczos step on propagator states | A gain of 0.0004 to 0.0017 on 6x32, but it can't be scored in time ([N-05](log/2026-12-23-N-05-MUSE.md)) |
| Freeing every backflow number | The energy rises: noise outweighs signal. Tie parameters by symmetry ([Q-10](log/2026-12-23-Q-10-CLAUDE.md)) |
| Charge period 6 on 8x48, second-neighbour fields, stripe-dependent kernels, better pair factors | Nothing, or worse ([Q-10](log/2026-12-23-Q-10-CLAUDE.md)) |
| Copy of the electron gas's projected three-electron field | Nothing: on a lattice it is a pair term ([N-10](log/2026-12-23-N-10-CLAUDE.md)) |
| Single-layer convolutional backflow (SCALE) | Not tried. In print it is no better than propagator backflow on 16x16 (-0.7529 against -0.7537), at 20,000 to 50,000 steps |

## Other cells

- **8x24 and 8x32 at 1/8 holes.** The values to beat are -0.7546 and -0.7547. Our state gives about that on 6-wide cells, so a miss is likely without rank 1. 8x32 is in the claim on wider cells. The network route, Q-13, needs a GPU.
- **4x16 cylinders at U = 2 (N-06)** are a long shot, claimed. The DMRG values there have large leftover variance (0.12 to 0.31).

## Can't be entered

- **AFQMC and fixed-node energies** are projections, not states, so the leaderboard lists them as reference values only.
- **Variational auxiliary-field states** hold many of the 16x16 records, but the verifier needs log psi for a given configuration and these states only give it as a noisy average.
- **DMRG on the 8x48 torus** would need far too large a bond dimension. That is our judgement, not a tested limit.

## Key formulas

- [Propagator backflow](library/formulas/propagator-backflow.md) and [its form with moments in the plane](library/formulas/propagator-backflow-in-plane-stripe.md)
- [Two-body response](library/formulas/two-body-response-on-determinant.md)
- [Nearest-neighbour backflow](library/formulas/nearest-neighbour-backflow-hubbard.md), the older form
- One Lanczos step: `psi_1(x) = psi(x) (1 + alpha E_loc(x))`, with alpha fitted

## Papers behind this page

Each paper has a file in [library/papers/](library/papers/), with the cells it covers, its main result and what to watch out for. [library/INDEX.md](library/INDEX.md) lists them all.

## Public code

| Code | Use | Licence |
|---|---|---|
| [varbench/methods](https://github.com/varbench/methods) | Reference values and parameters of plain backflow | Apache-2.0 |
| [alkaplan/qmbl-hubbard-6x48](https://github.com/alkaplan/qmbl-hubbard-6x48) | A 6x48 state at our filling to check a new kernel against | Apache-2.0 |
| [scidis-discoveries](https://github.com/OleSpjeldnas/scidis-discoveries) | The entry whose refit led to rank 1 | MIT |
| [NeuralHubbard](https://github.com/ChenAo-Phys/NeuralHubbard), [neural_gpeps](https://github.com/Chi-RZ/neural_gpeps) | Trained 16x16 weights for Q-13 | MIT |
| [LaQX](https://github.com/bytedance/laqx) | SCALE and ACE code, no weights found | MIT |

The propagator backflow paper names no public code. If an entry starts from someone else's weights, the leaderboard asks you to name them.

## Limits of this check

- Most paper facts were read by an AI reader working from the full text. We checked the Xu, Liu and Zhang, Marino, and Liang tables against the text ourselves. **Open the source before you rely on a number.**
- Not read: "Toward the thermodynamic limit with twist-conditioned neural network backflow" ([2612.27931](https://arxiv.org/abs/2612.27931)), because the page wouldn't load.
- Other teams' Hubbard pull requests were read from their files up to #164 on 2026-12-23. Their comments, and whether each is open or closed, weren't checked. All energies from open entries are the entrants' own runs.
- Our own energies are not official. The state of each pull request was read from its files on 2026-12-24.
