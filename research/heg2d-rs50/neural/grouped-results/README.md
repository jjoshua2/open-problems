# Longer training and bounded stochastic reconfiguration

**Bounded SR produced the larger paired reduction in both repeats.** Relative to their own starting states, the bounded continuations lowered energy by 1.566 ± 0.228 microhartree per electron. Continuing with global scaling lowered it by 0.783 ± 0.081. The direct paired contrast was 0.782 ± 0.175 in favor of bounded SR. Independent absolute estimates are too noisy to confirm the ordering, so both sets of models are retained.

## Design

Each comparison starts from one of the two archived regularized models for the square, 26-electron HEG2D cell at rs = 50. The checkpoint identifiers 310052 and 685120 refer to the original training seeds. Continuation uses fresh seeds 817039 and 518006 respectively. Neither repeat was selected on its initial energy.

Both arms train the same 1,075 neural and angular parameters. The original 49 coefficients remain frozen. The models still have 1,124 fitted parameters overall. Each fit adds 32 updates, using 20 chains and 144 observations per chain per update. The four runs total 368,640 training observations. Both arms use the same initialization and random seeds within a repeat. The first measured energies match. Later trajectories can diverge. The final state averages post-update weights 25 through 32, as specified in the training code before evaluation.

| Block | Normalization floor | Maximum absolute change per coefficient |
|---|---:|---:|
| Backflow readout | 0.060 | 0.035 |
| Neural Jastrow | 0.015 | 0.100 |
| Angular Jastrow | 0.040 | 0.030 |
| Backflow projection | 0.120 | 0.075 |

### Two update rules

**Global** reproduces the previous optimizer. It solves a regularized quadratic problem and shrinks the entire update until every limit is satisfied. The first update of each run was checked against the previous implementation to absolute tolerance 1e-12.

**Box** uses L-BFGS-B to minimize the same regularized quadratic with the individual bounds already imposed. It retains cross-covariances between groups. It then rescales the step if needed to keep the SR length at most 0.022. This last rescaling enforces the radius approximately in the optimization problem while keeping the final step feasible. If the resulting quadratic objective is worse than the global step, the implementation uses the global step. The proxy measures predicted local change. Only the fresh VMC evaluations test actual energy.

| Starting checkpoint | Mean global step | Mean box step | Box steps at radius |
|---|---:|---:|---:|
| 310052 | 0.00495 | 0.02170 | 23 / 32 |
| 685120 | 0.00540 | 0.02164 | 27 / 32 |

No global steps reached the overall radius. No box steps used the fallback or reached the 220-iteration ceiling. The CPU training jobs averaged about 142 seconds for global and 184 seconds for box. Runner hardware and load varied, so this is a matched sample budget comparison with no fixed wall-clock budget.

## Independent results

Changes are in microhartree per electron. Negative means the first model had lower energy. The last row compares both continuations directly on the same samples.

| Paired contrast | Start 310052 | Start 685120 | Mean ± estimated SE |
|---|---:|---:|---:|
| Global minus start | −0.709 | −0.858 | −0.783 ± 0.081 |
| Box minus start | −1.338 | −1.794 | −1.566 ± 0.228 |
| Box minus global | −0.629 | −0.936 | −0.782 ± 0.175 |

The models are available for both starting points. For 310052 see [global](global_310052.npz) and [box](box_310052.npz). For 685120 see [global](global_685120.npz) and [box](box_685120.npz). The [JAX adapter](../state_learned.py) loads the same parameter format as the preceding experiment.

Each repeat has two evaluation seeds. Each seed uses 32 independent chains of 512 configurations from a three-state mixture. The same configuration is evaluated for the starting checkpoint, global continuation and box continuation. The weights are the normalized contribution of each density to the mixture, self-normalized separately for each energy. The amplitude offsets come only from the training endpoints. The 65,536 shared configurations exclude all training observations. Every evaluation starts with 16,000 warmup moves and records every 26th step, with an extra opposite-spin exchange proposal every eight steps.

For each seed, the error is the larger of independent-chain and time-block estimates of the difference influence function. The table shows the larger of the propagated error and the estimated standard error across the two training repeats. The latter is imprecise with just two repeats. The bootstrap intervals resample entire chains within seeds and condition on the fitted models. The deletion test removes one chain at a time and keeps the four seeds equally weighted.

All four paired box-minus-global estimates favored box, with reductions of 0.659, 0.599, 1.247 and 0.624 microhartree per electron. All eight half-run comparisons had the same sign. The conditional 95% whole-chain bootstrap interval was [−1.045, −0.508]. Removing any one of the 128 chains gave a range of [−0.815, −0.751]. The largest bulk split R-hat for the energy difference influence functions was below 1.0022. The auxiliary mixture fractions reached 1.0148, so some slower mixing remains. Normalized weight overlap was at least 92.7%. This overlap is separate from serial dependence.

### Standalone check

Each of the four fitted models was also sampled directly on 40 chains of 768 observations. These 122,880 observations were independent of the paired runs. The mean across two fits was −0.019806149 ± 0.000000651 Ha/electron for global and −0.019805614 ± 0.000000807 for box. Each number averages two distinct fitted models.

The direct box-minus-global estimate was **+0.534 ± 0.991 microhartree per electron**. Its central value favors global, with uncertainty spanning zero. This differs from the paired estimate by about 1.31 combined standard errors. The paired measurement targets the difference more precisely because it cancels much of the variation common to both models. The current evidence supports testing bounded SR further. The absolute ranking remains uncertain.

## Reproduction

- [Run with all four training jobs and eight evaluations](https://github.com/jjoshua2/open-problems/actions/runs/49450066799)
- [Source frozen before sampling](https://github.com/jjoshua2/open-problems/commit/b4daadee70caf9fbe434b41ef3b18ad81346c2a9)
- [Numerical results](summary.json), [fit artifact digests](fit-artifacts.json) and [evaluation artifact digests](comparison-artifacts.json)

With NumPy and SciPy installed, run `python replay.py` in this directory to check the frozen checkpoint hashes, verify the matched run metadata and reconstruct the numerical summary from the raw chain data. No training is needed for this step. All four trained states passed the [JAX derivative and symmetry checks](../check_learned.py) on three test configurations each. The largest analytic energy error was below 2.18e-14 Ha/electron and the maximum discrepancy across the parameter derivatives was below 1.93e-10.

For new training, install the [pinned requirements](../../requirements.txt) and use the parent neural directory. Run `python test_grouped.py` for four deterministic optimizer checks. For example, `python grouped.py 310052 box` trains a continuation in the current directory and `python check_learned.py box_310052.npz` validates it. The [workflow](../../../../.github/workflows/heg2d-grouped.yml) passes the trained artifacts to evaluation. Running `python evaluate_grouped.py 362161` from the neural directory evaluates the files already in grouped-results. The direct seeds are 362163 and 910853 for global and 362164 and 910854 for box. The paired seeds are 362161, 362162, 910851 and 910852.

These are CPU research measurements. No new official verifier score or upstream submission is claimed.
