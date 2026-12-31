---
item: X-pyrochlore-size-refit
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: refit
core_hours: 0.682 CPU for solver sampling, 19.87 allocated vCPU-hours for both primary pairs and 5.98 for the variance pair. Replays and compilation separate.
gain: unknown
date: 2026-12-30
index_commit: 0d713b536cd46ed1ff1c7a69b3edc65e7cd54cda
system: Heisenberg/pyrochlore-2x2x6_96_P and Heisenberg/pyrochlore-3x3x3_108_P
method: Global quadratic refit then retained versus reset bond directions on a positive bridge
prior: X-spin-node-transfer, X-retained-direction-large, X-trained-cubic-magnets
baseline: 60ea2a5484b5bca83538671f8f8b84acee0207a2 bounded second-order checkpoints #245 c64aa34c and #325 3274734c
control: Passed matched parent recovery, all-bond identities, off-node replays and both pinned fixed-input checks. Naive dense reference failed one held-out tail fixture
comparison: 108 preview −0.49143359 ± 0.00002138 and 96 residual penalty −0.49747003 ± 0.00001818 per site. Both qualified with warnings. The 96 energy fit has unreliable sigma.
retry: Stop after the frozen variance pair. Independent remeasurement needed for the two candidates.
outcome: mixed
evidence: research only
evaluator: C++ and NumPy solver at df6f624d, confirmation at b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a, research-stable 248067cf and separate 8cd69713 preview for 108, research-stable 986670bb for the 96 residual penalty
artifacts: https://github.com/jjoshua2/open-problems/tree/ee4945ef8b69ff0a2182422257a20f8c8c318b2f/research/pyrochlore-size-refit
branch: research/pyrochlore-size-refit
commit: ee4945ef8b69ff0a2182422257a20f8c8c318b2f
pr: none
---

[Report, frozen coefficients and code](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit) · [Original plan](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/PLAN.md) · [Matched confirmation](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/confirmation.json) · [Primary measurements](https://github.com/jjoshua2/open-problems/actions/runs/52819291578)

The parent files match #245 c64aa34c89e91156937f3ee63843727e15149aadad0f718a6c213dc97207bded and #325 3274734c3349e0acf21e2dc63ed0250038063a28726787fbcb943ac7c62c70d0. Frozen orbitals, periodic nearest neighbors, balanced spins, 288 and 324 bonds checked against the research scorer. Energies are S·S per site. Both queued estimates have warm-up flags. Held-out parents reproduce them within 1.2 combined SE.

## Attempts

Each row uses a new seed. For each ID below, add 700 for the determinant preparation and 900 for the positive bridge. Half of the balanced chains start from random permutations and half from opposite pairs. Burn 160 then 96 sweeps, thin 2, 5% direct exchanges. Every action sums all swaps. No sample clipping. The [reproduction script](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/reproduce.sh) uses Python 3.12, g++ 14, NumPy and FP64, 8 OpenMP threads on AMD EPYC 9V74. Training and test draws are separate. Errors delete whole chains.

| Cell and stage | Seed | Chains × observations | Energy or effect | Evidence |
|---|---|---|---|---|
| 96 control | 391096 | 8 × 8 | Both image checks passed | [Replay](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/checks-sanity.json) |
| 108 control | 391108 | 8 × 8 | Both image checks passed | [Replay](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/checks-sanity.json) |
| 96 training | 392096 | 48 × 640 | Free t = 0.41110 and s = 0.03367 | [Fit](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/fit96.json) |
| 108 training | 392108 | 48 × 640 | Free t = 0.41661 and s = 0.03334 | [Fit](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/fit108.json) |
| 96 test A | 393096 | 64 × 768 | −0.49751779 ± 0.00003055 | [Results](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/result96.json), start split 2.03 SE |
| 96 test B | 394096 | 64 × 768 | −0.49757414 ± 0.00003117 | [Totals](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/chains96.npz), peak squared influence 6.59% |
| 108 test A | 393108 | 64 × 768 | −0.49140279 ± 0.00003132 | [Results](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/result108.json) |
| 108 test B | 394108 | 64 × 768 | −0.49142689 ± 0.00003523 | [Totals](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/chains108.npz), [reference discrepancy](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/checks-test1-.json) |
| 96 confirmation A | 396096 | 64 × 384 | History −13.03 ± 6.74 millionths | [Totals](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/confirm96.npz) |
| 96 confirmation B | 397096 | 64 × 384 | History −13.84 ± 7.14 millionths | [Totals](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/confirm96.npz) |
| 108 confirmation A | 396108 | 64 × 384 | History −12.28 ± 7.84 millionths | [15.14% squared influence, replayed](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/influence.json) |
| 108 confirmation B | 397108 | 64 × 384 | History −18.38 ± 6.53 millionths | [Totals](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/confirm108.npz) |

Both full fits clear the provisional queue comparison by more than 3 combined SE. The pooled 96-site estimate is −0.49754598 ± 0.00002188, 362.2 ± 35.7 millionths below #245. The 108-site estimate is −0.49141484 ± 0.00002350, 430.2 ± 38.3 millionths below #325. All chain omissions favor each fit. The naive 108 reference failed on row 27986. [Two independent midpoint reconstructions](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/replay.json) agreed within 4×10⁻⁹ scaled error. No rows dropped or seeds replaced.

[Matched controls](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/ablation.json) motivated [fresh confirmation](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/confirmation.json). Holding iterations and penalty fixed, adding diagonal powers to the bond fit gained 148.7 ± 20.9 and 193.1 ± 17.3 millionths. History alone in the combined space gained 13.4 ± 4.9 and 15.4 ± 5.1. Only the latter narrowly clears 3 SE. Bond-only history failed to clear the threshold on either cell. Variance regularization reduced variance 28% and 26% but worsened energies by 79.8 ± 7.2 and 75.7 ± 6.7 millionths. Use variance to check the fit and keep energy as the selection metric here.

## Measurement plan

Both frozen candidates passed log-amplitude and probe checks on 248067cf. The [pair plan](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/measure-20261230.json) ran at e464dd0ffd2c95319aaae976a5dc77034a5ec6f3. Both jobs reached parallel tempering. The table records the original plan. See results below. Each requests 65,536 observations per sampler, hybrid guided burn of 4,096 plus 16 ordinary sweeps, 256 × 16 replicas then 1,024 chains, compact energies and host dedup. Four hours per sampler, 335 minutes per job inside the workflow. Keep the two samplers together and never combine across pins.

| Cell | Job | Seeds | Evaluator |
|---|---|---|---|
| 96 | [163500620681](https://github.com/jjoshua2/open-problems/actions/runs/52819291578/job/163500620681) | 8809601 and 8809602 | research-stable 248067cfa4da20afa2d92c50c1670c1254aa2b9b |
| 108 | [163500620220](https://github.com/jjoshua2/open-problems/actions/runs/52819291578/job/163500620220) | 8810801 and 8810802 | separate [PR 33](https://github.com/jjoshua2/verifier/pull/33) preview 8cd69713244b5232d5efcbae429c99291da54b96 |

Archived public-pyrochlore-96 and public-pyrochlore-108 from the [run](https://github.com/jjoshua2/open-problems/actions/runs/52819291578). The [collector](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/collect.py) also prints public JSON as CARD lines with byte offsets in the base64 stream and SHA-256 of the original bytes. The decisions below account for skipped stages, tail stability, mixing, time and unreliable error flags. SOC 19 is already queued in [#641](https://github.com/quantum-many-body-leaderboard/open-problems/pull/641). The improved 64-site pyrochlore is in [#659](https://github.com/quantum-many-body-leaderboard/open-problems/pull/659). Neither is a new result from this study.

## Pyrochlore 108, completed 20:32 UTC

[Plan, both scorecards, full logs, diagnostics and independent recombination](https://github.com/jjoshua2/open-problems/tree/1d70f30640efa72674e77700b18c2aec0eb0467e/research/pyrochlore-size-refit/evidence/108) · [Staged entry](https://github.com/jjoshua2/open-problems/tree/9664010ddb575fed2665092c86595fff399c5b1f/submissions/Heisenberg/pyrochlore-3x3x3_108_P/2026-12-30_jjoshua2_projected-bond-diagonal)

[Both measurements](https://github.com/jjoshua2/open-problems/actions/runs/52819291578/job/163500620220) finished. Exit zero, passed, claim_ready and new_record in the **PR 33 research preview**. No unreliable sigma, skipped checks, nonfinite values or burn caps. These flags compare with the bundled −0.4871 row. The nominal improvement over the stronger pending #325 is **448.92 ± 37.09 millionths/site**. The inverse-variance estimate −0.4914335904 ± 0.0000213831 is 0.59 combined SE from the held-out estimate. No official score implied.

| Seed | Draws | Site energy ± SE | Wall s | Review |
|---|---|---|---|---|
| 8810801 | 65,536 | −0.4914370201 ± 0.0000325674 | 4199.4 | Hill 2.06, split-tail advisory below 2, maximum R-hat 1.0029. Dense fallback on 14,203 of 16,777,216 guide paths. |
| 8810802 | 65,536 | −0.4914309915 ± 0.0000283500 | 1072.1 | Hill 2.11, log-amplitude R-hat 1.0284 and high-amplitude mode warning. Energy R-hat 1.0052. Dense fallback on 14 of 4,194,304 paths. |

Warm-up and error agreement passed. Minimum guided physical changes were 2089 and 2030. The largest single draw accounted for 2.66% and 1.68% of variance. Samplers agree at 0.140 combined SE. The paired result uses 5.857 allocated CPU core-hours. The checkpoint hash was c17ed0821bb3d579c587817223556921095900e02a5bebd6a84113fde87e7189. Both the isolated research check and QMBL verifier d3af78f6 fixed-input check pass on all 254 configurations. This state was staged in the fork only. 

## Pyrochlore 96, completed 22:35 UTC

[Full scorecards, diagnostics, logs and ZIP](https://github.com/jjoshua2/open-problems/tree/50cf77542f5c10a7c30e8ef8811f498297cd4933/research/pyrochlore-size-refit/evidence/96) · [Artifact integrity and arithmetic](https://github.com/jjoshua2/open-problems/actions/runs/52854806684) · [Research job](https://github.com/jjoshua2/open-problems/actions/runs/52819291578/job/163500620681)

Exit zero and passed on 248067cf. The research scorer's nominal combination is −0.4975271497 ± 0.0000211218 per site. **The second sampler's uncertainty is unreliable.** The gap to #245 is 343.37 millionths per site, descriptive only. Do not rank by this SE or submit this state. No skipped checks, nonfinite fields or burn caps. Checkpoint fbe671473ae4fb5f7e9309f849dc5e7a3fec3cc7da9723d82e7510add243a5d9. Isolated amplitude checks passed on all 256 configurations.

| Seed | Draws | Site energy ± nominal SE | Wall s | Review |
|---|---|---|---|---|
| 8809601 | 65,536 | −0.4975374244 ± 0.0000286579 | 9329.7 | Hill 2.25, one draw has 5.18% of variance. 3827 guide replays. Energy R-hat 1.0006. |
| 8809602 | 65,536 | −0.4975149308 ± 0.0000312519 | 3284.0 | Hill 1.86 and sigma unreliable. Max R-hat 1.0284, energy R-hat 1.0065, modes warning. Two guide replays. |

The minimum counts of physical changes during guided burn were 2393 and 2297. Both thermalization checks passed. Tail problems in the full pair remain despite a stable bridge comparison. The two estimates agree to a nominal 0.53 combined SE. The early queue values and solver checks remain separate.

## Variance test on 96

Test the already frozen extvar state once on 96. It uses a 0.1 squared-residual penalty, a distinct wavefunction with 28% less sampled variance (0.003684 vs 0.005134) and a smaller energy gain. Original screening estimate −0.49746614 ± 0.0000208. Both screening seeds cleared the queue at 3 combined SE and every omission favored it. Keep the baseline state, all warnings and the first verdict intact. Use current research-stable 986670bb, new seeds 8909601 and 8909602, same sampling plan, 4 hours per sampler, 335 minutes for the pair. Require no unreliable SE, both samplers qualified, no nonfinite values and >3 combined SE below #245. Stop after this pair whatever the outcome. No joint estimate across states.

[Variance pair](https://github.com/jjoshua2/open-problems/actions/runs/52855411468/job/163623277710) · [Distinct checkpoint](https://github.com/jjoshua2/open-problems/tree/fe62e1ebd1ae7eb7c64ff82a8c430d000b4fa66a/research/pyrochlore-size-refit) · [Frozen plan](https://github.com/jjoshua2/open-problems/blob/38b2ac3b3616e896814cfc40956f46666e3b6af3/research/pyrochlore-size-refit/variance-plan.json). Launched at 22:43 UTC on December 30. The planned work is complete.

[Full archive, audit, raw logs and diagnostics](https://github.com/jjoshua2/open-problems/tree/ee4945ef8b69ff0a2182422257a20f8c8c318b2f/research/pyrochlore-size-refit/variance-evidence) · [Export comparison](https://github.com/jjoshua2/open-problems/blob/ee4945ef8b69ff0a2182422257a20f8c8c318b2f/research/pyrochlore-size-refit/check_export_order.json) · [Upstream amplitude check](https://github.com/jjoshua2/open-problems/actions/runs/52868947727) · [Staged 96-site entry](https://github.com/jjoshua2/open-problems/tree/7acc0c61fd10bcf2cf52ed59edd132e7cc9b8a83/submissions/Heisenberg/pyrochlore-2x2x6_96_P/2026-12-30_jjoshua2_projected-bond-diagonal)

The distinct 96-site state finished on December 31 at 00:14 UTC (December 30 in Maryland). It passed on research-stable 986670bb285847f33a3fe917b9f64bea7a374723. Both samplers qualified. No unreliable uncertainties, nonfinite fields, skipped kernel checks or burn caps. Both warned. The inverse-variance result is **−0.4974700312 ± 0.0000181778 per site**, nominally **286.25 ± 33.55 millionths below #245** or 8.53 combined SE. The two measurements differ by 0.031 combined SE. The queued comparison includes its provisional uncertainty. The research scorer's new_record flag compares against its bundled reference. QMBL has yet to score this candidate.

| Seed | Draws | Energy per site ± SE | Wall s | Warnings and checks |
|---|---|---|---|---|
| 8909601 | 65,536 | −0.4974694973 ± 0.0000249873 | 4291.5 | Hill 2.21, some split tail estimates below two. Energy R-hat 1.0011. Largest draw 3.54% of variance. |
| 8909602 | 65,536 | −0.4974706313 ± 0.0000264932 | 1091.6 | Hill 2.56, log-amplitude R-hat 1.0310, energy R-hat 1.0091, modes and thermalization warnings including a 16.7% MSER cut diagnostic. Largest draw 3.74%. |

Both used the planned 4,096 + 16 sweeps, with 256 × 16 tempered replicas and 1,024 untempered chains respectively. Minimum counts of guided physical moves were 2,454 and 2,378. Dense replays numbered 4,008 and 2. Checkpoint SHA-256 6eb942b7967c9494c1f812ef9c098b1f09f05376f80abdd6254e21c65c6fbae9. Reference configurations SHA-256 dc0262edb5e085e4d805a932f7052103c1cc3a026a65c7ac5d7b81d5f6a6455b. The research and [upstream d3af78f6 fixed-input checks](https://github.com/jjoshua2/open-problems/blob/3dab2811d45654c5347127bd9268dc7622971a2b/research/pyrochlore-size-refit/variance-evidence/upstream.log) passed on all 256 configurations. The upstream maximum log-magnitude error was 4.02 × 10⁻¹¹ or less with zero phase error. The 96-site exports differ only in the coefficient block. All log amplitudes were identical under shuffled batch sizes 1, 31, 32 and 97 for each state. The full ZIP SHA-256 matches the artifact digest. Recomputing the energy and SE from the two raw cards reproduced the pair within 1e−12.

## What transferred

Use energy as the objective, and consider a modest squared-residual penalty when extreme local energies make the result hard to verify. In the paired screens the penalty lowered variance per site in all 128 chains on each cell. The changes were −0.001450 ± 0.000047 on 96 and −0.001598 ± 0.000062 on 108. It cost about 80 and 76 millionths in energy. For the full 96-site runs, divide Pauli variance by 16N. The two samplers changed from 0.005175 to 0.003846 and from 0.005837 to 0.003668. These are descriptive reductions of 26% and 37%. Both the checkpoint and seeds changed and the original second moment is unstable. This comparison does not isolate the cause of the improved error flag. No additional pairs or post-hoc cuts.

The strongest improvement came from extending the space with diagonal products. Retaining a direction helped a little on both magnets. The [25+25 Hubbard control](2026-12-30-X-hubbard-charge-25-transfer-Codex.md) found no resolved advantage for retention. Every local exchange is evaluated here, while configuration averages remain sampled. For a fully contracted variance see [SOC 19](../research/impurity-variance-step/README.md).

**Decision.** The lower-variance 96-site state and preview 108-site state are staged in separate branches on the fork with all warnings intact. Withhold the energy-only 96 state. No new official record or public submission for these magnets. Independent remeasurement is the remaining test.

[Final validation](https://github.com/jjoshua2/open-problems/actions/runs/52878225087) finished at 05:40 UTC on December 31. Both candidate trees use the same upstream base 532ac158. In a combined checkout of the two proposals all 25 upstream tests passed and the validator accepted all 136 entries. The same run verified the pins and three matched claim headers at [index snapshot 07c6247d](https://github.com/jjoshua2/open-problems/commit/07c6247d59afeaca758e9c7e84b8105ee577845f). The evidence audit found no conflicting labels. Format validation and fixed-input checks do not remeasure an energy.
