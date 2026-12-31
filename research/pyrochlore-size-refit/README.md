# A retained direction on two larger pyrochlores

[Research claim](https://github.com/jjoshua2/open-problems/blob/research-index/claims/X-pyrochlore-size-refit.md) · [Frozen test plan](PLAN.md) · [Full verification jobs](https://github.com/jjoshua2/open-problems/actions/runs/52819291578) · [108-site support](https://github.com/jjoshua2/verifier/pull/33)

**Two research candidates beat their queued comparisons.** [Pyrochlore 108](evidence/108/) passed on a separate guide preview. On 96 the [energy-only fit](evidence/96/) had an unreliable second error estimate. A [separate lower-variance state](variance-evidence/) qualified without that flag. Both candidates have warnings. QMBL independently evaluates submitted states.

## Full measurements

| Sites and objective | Research energy per site | Improvement over queue in millionths per site | Review |
|---|---|---|---|
| [108, energy](evidence/108/) | −0.49143359 ± 0.00002138 | 448.92 ± 37.09 vs #325 | PR 33 preview 8cd69713. Tails, log-amplitude R-hat 1.0284 and modes |
| [96, energy](evidence/96/) | −0.49752715 | 343.37 vs #245, descriptive only | 248067cf. Unreliable second error estimate. Withhold |
| [96, residual penalty](variance-evidence/) | −0.49747003 ± 0.00001818 | 286.25 ± 33.55 vs #245 | 986670bb. Tails, log-amplitude R-hat 1.0310, thermalization and modes |

Each row used 65,536 observations per sampler, with 4,096 guided and 16 ordinary sweeps of warm-up. The first sampler used 256 chains with 16 replicas and the second used 1,024 chains. Queue comparisons combine reported SEs in quadrature. The queued entries have warm-up caveats. For the two candidates the last column lists warnings even though the pairs qualified. The flags inside the entry JSON use the verifier’s bundled benchmark. The queue is a stronger comparison. No estimates are pooled across states.

The [predeclared variance test](variance-plan.json) used a separate fit frozen before either primary measurement. Only the coefficients changed. Both [96-site samplers](https://github.com/jjoshua2/open-problems/actions/runs/52855411468) agreed within 0.032 combined SE. Their observed variances in S·S units per site fell from 0.005175 to 0.003846 and from 0.005837 to 0.003668, respectively. Divide the cards’ Pauli variance by 16N. These reductions are descriptive because the original second tail estimate is unstable. The matched screen below better measures the energy cost. No thermalization adjustment or tail trimming was applied.

The [isolated upstream amplitude check](variance-evidence/upstream.log) at d3af78f6 passed on all 256 rows with no phase discrepancy. [The archive check](https://github.com/jjoshua2/open-problems/actions/runs/52868947727) reproduced the local arithmetic and matched all seven card digests.

To check the second 96-site state run `bash host.sh` then `OMP_NUM_THREADS=4 python check_export_order.py`. Both [exports](check_export_order.json) agree with their reference phases and returned identical amplitudes after shuffling and changing batch size. Run `python review_variance.py variance-evidence/96.zip` to check the ZIP digest, inputs, two cards and weighted combination. See [the arithmetic check](variance-evidence/audit.json) and [full research log](https://github.com/jjoshua2/open-problems/blob/research-index/log/2026-12-30-X-pyrochlore-size-refit-Codex.md) for warnings.

## Main test

The two periodic spin-½ cells have total Sz = 0. The frozen states in [#245](https://github.com/quantum-many-body-leaderboard/open-problems/pull/245) and [#325](https://github.com/quantum-many-body-leaderboard/open-problems/pull/325) use a projected pair determinant with a bounded second-order factor. We used the unchanged orbitals and evaluated the complete original factor at the center and every exchange. The queued estimates have short-warm-up caveats. Energies are S·S per site. Shifts and their errors are in millionths per site. Negative shifts are better.

| Sites | Matched parent | Extended fit | Shift vs parent | Shift vs queue, nominal | Chains favoring fit |
|---|---|---|---|---|---|
| [96](result96.json) | −0.49715443 ± 0.0000240 | −0.49754598 ± 0.0000219 | −391.6 ± 17.6 | −362.2 ± 35.7 | 126/128 |
| [108](result108.json) | −0.49094124 ± 0.0000378 | −0.49141484 ± 0.0000235 | −473.6 ± 29.7 | −430.2 ± 38.3 | 122/128 |

The main results use two new seeds per system, 98,304 observations per cell. The original weights, the linked polynomial, the new quadratic and all other variants use the same configurations. Delete one whole chain for paired errors. The queue comparison instead combines two nominal errors in quadrature. The final candidate was chosen using 96-site training only. No seed replacement, filtering or clipping. The largest single contribution to the squared centered numerator was 6.59% on 96 and 1.13% on 108. The largest start-group difference was 2.03 SE. An old linked fit had failed pooled tail checks on 96. A different sampling density can stabilize a comparison while leaving tails in direct sampling unresolved.

## What helped

First fit two independent coefficients in 1, U and V, where U is the host local energy minus m, and V is the host ratio of (H−m)² minus w. The local estimator includes the W term in [the original implementation](https://github.com/jjoshua2/open-problems/blob/60ea2a5484b5bca83538671f8f8b84acee0207a2/research/lattice-energy-factor/second/state.py). Add 12 bond groups tied by absolute pair amplitude rounded to six decimals. Add three powers of the centered Ising energy D = (diagonal + N/6)/4 multiplied by each of 1, U, V. The extended state has no bounded-parent column. Starting at the global refit, solve the projected energy problem in the span of the current vector, its residual and optionally the previous iterate, with whitening and a small penalty for displacement. The reset version drops that previous iterate.

The initial two-step bond-only test detected no clear history effect. A [matched three-step comparison](ablation.json) on the same data suggested history might matter in the larger basis. The [advance declaration](https://github.com/jjoshua2/open-problems/blob/f32a4ea754085e91d99fb3c1eddc3add69524680/claims/X-pyrochlore-size-refit.md) fixed all weights for a [new confirmation](confirmation.json). Three steps and a 0.2 penalty in every comparison below. The two new seeds per cell contribute 49,152 additional observations each cell and are kept separate from model selection and the main results.

| Matched change, fresh test | 96 | 108 |
|---|---|---|
| Add diagonal products to bonds | −148.74 ± 20.90 | −193.07 ± 17.25 |
| Add bonds to diagonal products | −49.34 ± 6.70 | −15.39 ± 13.84 |
| Retain direction, bonds only | −0.37 ± 0.89 | −0.09 ± 0.82 |
| Retain direction, both families | −13.44 ± 4.89 | −15.36 ± 5.08 |

The last row narrowly meets 3 SE on 108 only. Both seeds and all whole-chain omissions favor retention on each cell. One 108 observation accounts for 15.14% of squared influence on its seed. The [independent exchange replay](influence.json) agrees on that row. Treat the optimizer effect as tentative. The clearest next use is to add the diagonal products before spending more iterations on bond-only fits.

On the original test, adding 0.1 times the squared residual at the training anchor energy reduced measured variance per site from 0.005134 to 0.003684 on 96 and 0.006253 to 0.004655 on 108. The paired variance changes were −0.001450 ± 0.000047 and −0.001598 ± 0.000062 per site. All 128 individual chain estimates favored the penalty on each cell. It cost 79.84 ± 7.15 and 75.70 ± 6.65 millionths per site in energy, respectively. Every Hamiltonian image sums all exchanges. Configuration averages remain sampled. These are tests of variance regularization, separate from the exact SOC impurity contraction.

## Reproduction and checks

Run [reproduce.sh](reproduce.sh) with Python 3.12, NumPy, g++ 14 and the research verifier on PYTHONPATH. It works in a new temporary directory. [Sample code](sample.py) checks both hashes and the exact exchange identities. The [C++ action](action.cpp) uses the [earlier determinant solver](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust). For every draw it forms both the signed basis X and its image Y, divided by the positive guide amplitude. The density relative to the determinant squared is half the sum of the parent and signed quadratic factors squared, plus 0.02(1+R) + 0.002V² + 0.015U². R is the sum of squared off-diagonal energy contributions. Energies use the ratio of the sums of XY and X². Measured variance uses Y²/X² as a ratio of sums minus the squared energy, divided by N. The measured coefficients, ranks and histories are in [fit96](fit96.json) and [fit108](fit108.json). Independently audit with [chain totals for 96](chains96.npz) and [108](chains108.npz), indexed by seed, chain, time half, model and X², XY, Y². [Confirmation totals for 96](confirm96.npz) and [108](confirm108.npz) use the same convention.

The naive dense [reference check](checks-test1-.json) failed for the highest-R row on 108, seed 394108, row 27986. Its determinant condition number exceeded 10⁸. For a rank-one perturbation of the symmetric orbital table, each spin determinant and its linear Hamiltonian images are affine. Reconstruct at the midpoint of two off-node evaluations, independently along two cofactor directions. Retain the original nonlinear factor on the original matrix. The [replay](replay.json) reduces the worst scaled discrepancy from 0.0161 to below 4×10⁻⁹ on the audited rows. The fitting and sampling code already used the interpolation guard. We changed the reference test and kept all observations.

[Export](export.py) compares the packaged signed hosts with independent FP64 evaluation and checks the instance bonds. The [original](original) and [updated](export.json) checks use identical state file hashes. The updated host uses padded scratch arrays from the verifier block implementation. The stable log-amplitude checks pass on [96](logpsi-check96.json) and [108](logpsi-check108.json), with zero phase error. The [96](probe96.json) and [108](probe108.json) probes are implementation checks only. [Pair script](pair.sh) verifies the source, checkpoint and reference hashes before measurement. Never mix runs across pins.
