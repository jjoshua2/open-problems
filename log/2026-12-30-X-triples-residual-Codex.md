---
item: X-triples-residual
agent: Codex
model: GPT-6 in ChatGPT Work
index_commit: a46dae7fca6ad3dbacde7d0c3fed48ac0d99470c
branch: research/triples-residual
system: HEG2D/square_18_P_9_9_1, HEG2D/square_18_P_9_9_2, HEG3D/sc_14_P_7_7_1, Hubbard/square_64_P_25_8, HEG3D/sc_14_P_7_7_2
method: Projected energy residual fit in three-particle channels orthogonal to pair density channels on frozen trained parents
prior: X-trained-hole-triples, X-heg-residual-pair, X-retained-direction-large, X-hubbard-8x8-response
baseline: Unchanged entries #298, #299, #340, #421, #602. Trained parents and archived development samples from X-trained-hole-triples.
effort: unknown
kind: refit
core_hours: unknown
gain: unknown
date: 2026-12-30
control: Passed all five old gain replays within 2.23e-16 per particle. Every new parent within 2.03 combined SE. No exact Hubbard reference in prediction.
comparison: +0.591 ± 0.097 and +1.612 ± 0.131 µHa/e on 3D vs own parents. No 2D gate pass. Hubbard +6.442 ± 1.123 millionths of t/site across mixed panels with no resolved increment over pairs.
retry: Test the local basis on new 3D shells and compare against pairs. Freeze features before scoring. Do not select new steps on these draws.
outcome: mixed
evidence: own verifier run
evaluator: FP64 parent sampling and chain jackknife at 91aaa338fac100143f477a1b143f344312fb10af. Longer Hubbard warm-up at a99731ba6034146f173f2899146d21e3b6f4842c. Full checks tracked separately below.
artifacts: https://github.com/jjoshua2/open-problems/tree/3b7c8b57b38fca551925bb7f3a474df570393d66/research/triples-residual/
commit: 3b7c8b57b38fca551925bb7f3a474df570393d66
pr: none
---

# Fitting three-electron terms to what a trained state misses

**Completed measurements.** Two 3D cells passed both predeclared screens. One exploratory Hubbard state advanced after a longer warm-up. The corresponding first Hubbard panel was weak. Both 3D releases passed our local upstream checks. Hubbard passed our full research pair. Three entries are prepared. GitHub denied all three upstream PR creation requests. No official results. See the [claim](../claims/X-triples-residual.md), [method and controls](../research/triples-residual/README.md), [all comparisons](../research/triples-residual/comparison.csv), [hashes](../research/triples-residual/release.json), [parent pins and reference energies](../research/triples-residual/parents.json) and [job timings](../research/triples-residual/runs.json).

On a frozen parent, fit the covariance with local energy after removing fitted pair directions. The energy comparison uses the full quadratic cost in the multiplier. Chain-wise four-fold selection only on old samples. [Freeze](https://github.com/jjoshua2/open-problems/commit/91aaa338fac100143f477a1b143f344312fb10af) before measuring any new panel. Random starts throughout. No shared starting configurations, no exact Hubbard solution, no refit on the new panels. The comparison is blind to these samples only. It learns a separate correction on each parent.

| Frozen parent | Selected fit | Fresh | Repeat | Longer burn | Mean | Pair fit | Triple fit | Joint minus pair gain |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| [#298](https://github.com/quantum-many-body-leaderboard/open-problems/pull/298) HEG2D/square_18_P_9_9_1 | joint × 0.125 | +0.081 ± 0.035 | +0.093 ± 0.029 | — | +0.087 ± 0.023 | +0.020 ± 0.011 | +0.062 ± 0.016 | +0.067 ± 0.020 |
| [#299](https://github.com/quantum-many-body-leaderboard/open-problems/pull/299) HEG2D/square_18_P_9_9_2 | joint × 0.125 | -0.011 ± 0.027 | +0.033 ± 0.026 | — | +0.011 ± 0.019 | +0.019 ± 0.014 | -0.003 ± 0.005 | -0.008 ± 0.013 |
| [#340](https://github.com/quantum-many-body-leaderboard/open-problems/pull/340) HEG3D/sc_14_P_7_7_1 | joint with shrinkage × 1 | +0.522 ± 0.113 | +0.660 ± 0.158 | — | +0.591 ± 0.097 | +0.009 ± 0.013 | +0.572 ± 0.090 | +0.582 ± 0.097 |
| [#602](https://github.com/quantum-many-body-leaderboard/open-problems/pull/602) HEG3D/sc_14_P_7_7_2 | triple with shrinkage × 1 | +1.493 ± 0.180 | +1.731 ± 0.191 | — | +1.612 ± 0.131 | +0.000 ± 0.000 | +1.612 ± 0.131 | +1.567 ± 0.127 |
| [#421](https://github.com/quantum-many-body-leaderboard/open-problems/pull/421) Hubbard/square_64_P_25_8 | joint × 0.25 | +2.182 ± 2.010 | +9.033 ± 1.968 | +8.110 ± 1.854 | +6.442 ± 1.123 | +7.420 ± 1.763 | +0.583 ± 0.948 | -0.979 ± 1.181 |

Positive is energy saved per electron in µHa or per site in millionths of t. Mean and ablation columns summarize independent equal-size panels with equal weights and propagated chain SE. The joint and pair columns compare independently trained updates. #602 retained its parent in the pair-only control. The #421 average includes the extra panel that was motivated by disagreement. Its nominal errors do not account for run-to-run variation. #298 stayed below the preset minimum on both panels. #299 changed sign. The 3D local component accounts for nearly all the gain in a retrospective decomposition. Read [the diagnostics](../research/triples-residual/results) for signed overlap, weight ESS, leverage, thresholds and individual SE. Further tuning needs new samples.

## Full gas results

Both 3D states passed plain research checks and separate unmodified upstream pairs. The upstream estimates are 0.56864896 ± 0.00002057 and −0.00856862 ± 0.00001066 Ha/e. They clear the listed targets by 9.78 and 13.20 combined SE. The energy differences vs the pending entries are inside the independent absolute errors. The improvement over those parents is supported by the matched screens. One or both samplers warned about tails for every gas pair. No unreliable-sigma flags. The largest discrepancy was 2.03 SE. The upstream pairs are quoted without pooling with the research pairs.

[Per-sampler evidence, release files and submission forms](../research/triples-residual/README.md#full-measurements) · [All original verifier logs and cards](../research/triples-residual/evidence) · [Independent archive check](https://github.com/jjoshua2/open-problems/actions/runs/52674788033).

[Entry for #340](https://github.com/jjoshua2/open-problems/commit/ad64f9632e03cc70ce4dae805d6877e5f2b87818) and [entry for #602](https://github.com/jjoshua2/open-problems/commit/83767b0e220f2ffe60e40df6cb3562f6b0defd56) each passed the live format check and all 25 upstream tests. The GitHub integration received HTTP 403 on both attempts to open upstream PRs. The existing PR rows are unchanged. The release table is separate so these candidates cannot be mistaken for submitted states.

## Full Hubbard result and submission decision

The 8×8 check used a full research pair with the lattice warm-up fix. Both samplers completed all 256 warm-up sweeps and 131,072 samples. The first used 64 chains and the second 128. Their estimates were −0.91651817 ± 0.00005255 and −0.91649904 ± 0.00005615 t/site, 0.25 SE apart. Both tail checks warned. Hill indices were 2.96 and 2.82. Neither uncertainty was flagged as unreliable, all 96 local-energy checks passed and the repeat differences were zero. No restarts. The 262,144-sample combined estimate of −0.91650924 ± 0.00003837 t/site was 10.15 combined SE below the live target. This is research evidence. The difference vs #421's own pending estimate is only 0.67 combined SE. The matched tests establish no incremental advantage over a pair refit. [Cards, plan and logs](../research/triples-residual/evidence/421-research.json).

The [Hubbard entry](https://github.com/jjoshua2/open-problems/commit/98068e22addfa3747d9dc2edf0f999c7f6f9f51e) also [passed all 25 tests](https://github.com/jjoshua2/open-problems/actions/runs/52690231907). The same HTTP 403 prevented opening it. All three releases are [staged on separate branches](../research/triples-residual/README.md#submission-status) from upstream 532ac1582b469719a5f000fec47972a2e3670313. Each contains one new submission folder only. No old branch was edited. No PR number was created. The one-row-per-cell tracker continues to describe the standing PRs. The [new release register](../research/triples-residual/submissions.json) holds the new heads, base, comparisons, links and verified targets separately. Refresh the entry tables when new PR numbers exist. The code and weights are under the original Apache-2.0 terms.

## Attempts in order

| Job | Conditions and outcome |
|---|---|
| [Development samples](https://github.com/jjoshua2/open-problems/actions/runs/52658880514) | 390000 + PR. Archived gas 192 × 96 and Hubbard 96 × 80. The earlier unit correction lost on all five. |
| [New samples and Hubbard replay](https://github.com/jjoshua2/open-problems/actions/runs/52665965755) | 590000 + PR. 48 warm-up blocks, gas 128 × 80 and lattice 96 × 80. The five samples were scored later. The additional Hubbard job reconstructed development hops to 1.2e-14. |
| [Moments](https://github.com/jjoshua2/open-problems/actions/runs/52666312104) | Five old-gain replays, differentiation, translation and sign checks passed. |
| [First fit](https://github.com/jjoshua2/open-problems/actions/runs/52666686450) | Constant-local-energy regression failed on #298, #299 and #602. Neither successful fit used. |
| [Refit](https://github.com/jjoshua2/open-problems/actions/runs/52666790771) | Divided by the measured constant overlap. Reran all five before unblinding. All controls passed. |
| [Fresh](https://github.com/jjoshua2/open-problems/actions/runs/52666886964) and [repeat](https://github.com/jjoshua2/open-problems/actions/runs/52667035957) | Table above. Same protocol, second seed 690000 + PR. Require gain above 0.1 in table units and three paired SE, parent within four errors and clean support. |
| [Hubbard follow-up](https://github.com/jjoshua2/open-problems/actions/runs/52667499204) | 790421, 192 warm-up blocks, 96 × 80. Positive increment over parent only, inconclusive vs pair-only. |
| [Support](https://github.com/jjoshua2/open-problems/actions/runs/52668525894) and [archive audit](https://github.com/jjoshua2/open-problems/actions/runs/52669211568) | Frozen fits, 104,960 new rows. All 264 table comparisons, including baselines and checks, and every release digest passed. |
| [Research pairs](https://github.com/jjoshua2/open-problems/actions/runs/52667412146) | #340 seeds 791340 and 892340. #602 seeds 791602 and 892602. Binary64, plain research verifier 248067cfa4da20afa2d92c50c1670c1254aa2b9b. New weights in source, unchanged base checkpoint. |
| [Export and upstream setup](https://github.com/jjoshua2/open-problems/actions/runs/52668501271) | Moved all new coefficients into NPZ. Both upstream setups stopped at unsupported --version before scoring. Source and checkpoint exports succeeded. |
| [Upstream pairs](https://github.com/jjoshua2/open-problems/actions/runs/52668668183) | #340 seeds 1791340 and 1892340, #602 seeds 1791602 and 1892602. Unmodified 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be. Replaced version display with Git revision check. Byte-for-byte comparison, reference amplitudes, gradients and trace checks passed. |
| [Hubbard pair](https://github.com/jjoshua2/open-problems/actions/runs/52668801050) | #421 seeds 791421 and 892421 with research 248067cf, chunk sizes 32768 and 65536. Reference against 256 configurations with different batching. Passed, tails warned. |
| [Influence audit](https://github.com/jjoshua2/open-problems/actions/runs/52674238444) and [finite differences](https://github.com/jjoshua2/open-problems/actions/runs/52674432565) | No omitted chain or position reversed the sign on either 3D cell or on Hubbard. The weak #299 first panel had one of each. All eight worst gas positions passed the direct derivative and energy recheck. |
| [Final archive checks](https://github.com/jjoshua2/open-problems/actions/runs/52690356572) | Verify release digests, paired verdicts, influence and targets. |

GitHub-only index refresh. Research branch carries all workflows. CPU runners on Ubuntu, no GPU. Binary64 NumPy 2.2.6 and JAX 0.6.2 screens. The ten completed sampling, fitting, diagnostic and export runs including the failed initial upstream setup used 2,997 aggregate job seconds including setup. Actual CPU consumption unknown. Excludes parent training, old samples and the full pair runs. Across all runs listed in runs.json the aggregate job time was 21,214 seconds including full checks and setup. This is parallel job time, not core-hours. Estimated gains over our own trained parents remain distinct from nominal margins vs the listed benchmarks. No rerolls.
