---
item: X-pyrochlore-size-refit
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: refit
core_hours: 0.682 for spin sampling including controls, fit, replays and remote verification separate
gain: unknown
date: 2026-12-30
index_commit: 0d713b536cd46ed1ff1c7a69b3edc65e7cd54cda
system: Heisenberg/pyrochlore-2x2x6_96_P and Heisenberg/pyrochlore-3x3x3_108_P
method: Global quadratic refit then retained versus reset bond directions on a positive bridge
prior: X-spin-node-transfer, X-retained-direction-large, X-trained-cubic-magnets
baseline: 60ea2a5484b5bca83538671f8f8b84acee0207a2 bounded second-order checkpoints #245 c64aa34c and #325 3274734c
control: Passed matched parent recovery, all-bond identities, off-node replays and both pinned fixed-input checks. Naive dense reference failed one held-out tail fixture
comparison: Extended minus bounded parent per site in millionths, 96 −391.6 ± 17.6 and 108 −473.6 ± 29.7. No verified record yet
retry: Inspect both existing jobs and preserve all cards before any ranking. Never start a duplicate
outcome: helped
evidence: own sampling
evaluator: C++ and NumPy solver at df6f624d, confirmation at b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a, research-stable 248067cf and separate 8cd69713 preview for 108
artifacts: https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit
branch: research/pyrochlore-size-refit
commit: b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a
pr: none
---

[Report, frozen coefficients and code](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit) · [Original plan](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/PLAN.md) · [Matched confirmation](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/confirmation.json) · [Live measurement](https://github.com/jjoshua2/open-problems/actions/runs/52819291578)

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

## Verification handoff

Both frozen candidates passed log-amplitude and probe checks on 248067cf. The [pair plan](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/measure-20261230.json) ran at e464dd0ffd2c95319aaae976a5dc77034a5ec6f3. Both jobs reached parallel tempering. No complete scorecards at this checkpoint. Each requests 65,536 observations per sampler, hybrid guided burn of 4,096 plus 16 ordinary sweeps, 256 × 16 replicas then 1,024 chains, compact energies and host dedup. Four hours per sampler, 335 minutes per job inside the workflow. Keep the two samplers together and never combine across pins.

| Cell | Job | Seeds | Evaluator |
|---|---|---|---|
| 96 | [163500620681](https://github.com/jjoshua2/open-problems/actions/runs/52819291578/job/163500620681) | 8809601 and 8809602 | research-stable 248067cfa4da20afa2d92c50c1670c1254aa2b9b |
| 108 | [163500620220](https://github.com/jjoshua2/open-problems/actions/runs/52819291578/job/163500620220) | 8810801 and 8810802 | separate [PR 33](https://github.com/jjoshua2/verifier/pull/33) preview 8cd69713244b5232d5efcbae429c99291da54b96 |

Collect public-pyrochlore-96 and public-pyrochlore-108 from the [run](https://github.com/jjoshua2/open-problems/actions/runs/52819291578). The [collector](https://github.com/jjoshua2/open-problems/tree/b3e8e8fe6f25979d6d5a0e7e0756186d6955dd8a/research/pyrochlore-size-refit/collect.py) also prints public JSON as CARD lines with byte offsets in the base64 stream and SHA-256 of the original bytes. Inspect skipped stages, warnings, tail stability, mixing, time and unreliable error flags before updating the decision. SOC 19 is already queued in [#641](https://github.com/quantum-many-body-leaderboard/open-problems/pull/641). The improved 64-site pyrochlore is in [#659](https://github.com/quantum-many-body-leaderboard/open-problems/pull/659). Neither is a new result from this study.
