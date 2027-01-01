# Historical uncertainty and warm-up audit

The strongest reasons to repeat a measurement are the early-window shift on **#344**, the concentration of the sample variance on **#414, #429, #461 and #325**, and the already discordant historical HEG pair on **#98**. The material checked here supports targeted reruns. It does not establish a correction to a published energy, a misgraded record, or a count of false positives.

Scope is the frozen 501-row replay map and research index at `4bbf2fd87c83d5afafbd206710ebb42144d90732`. This audit excludes MPS and makes no inference about HEG twists. **historical_flags.csv** names 43 distinct PR/instance/checkpoint combinations in 86 evidence rows. Rows can overlap. PR numbers refer to open-problems. Historical log sources are Git blob IDs, score paths are relative to the index, and summary tables are relative to its audit directory.

## Lattice evidence

Of 134 submissions outside HEG and MPS, 133 had readable log files matching the Git blob ID in the frozen PR head, including the same metadata blob as the map. #171 was unavailable. Only 37 logs contained the literal Hill tail index label. Seven explicitly warned that sigma was unreliable (#245, #246, #325, #326, #343, #344, #429). The archive's reported_warnings.csv identifies **16** head-matched submissions with at least one Hill estimate below two, including those seven. #418 reached 0.97. A finite-sample Hill estimate is a warning, not proof of infinite variance.

Of 18 weight-matched independent spin diagnostic repeats in followup/spin_repeats.csv, **13 necessarily trigger the new sparse-draw warning** on their long diagnostic series. For maximum centered-square share f, at most floor(4/f − 3) draws can reach half the maximum absolute residual. The largest contributes f and every additional such draw contributes at least f/4. Require f ≥ 5% and this upper bound ≤ floor(√n), where n is chains × 512. The five remaining summaries cannot determine the full gate. The bound uses the archived shares at their printed precision. This is a sufficient test only. Missing chain-level contributions also preclude the second influence check.

| PR | One draw’s share | Maximum shift on omitting one draw, in submitted sigma units |
|---|---:|---:|
| #414 | 48.5% | 1.96 |
| #461 | 29.0% | 2.89 |
| #429 | 24.2% | 4.50 |
| #325 | 23.1% | 2.79 |

These ratios compare a shorter diagnostic series with published precision for scale. They are neither significance tests nor grounds for deleting observations. The CSV includes all guaranteed cases and exploratory spin short-vs-long contrasts beyond two paired standard errors, including #413 at +3.11. The spin contrast compares the first 64 draws after 16 sweeps with the first 64 after 4,096 sweeps. Among six checkpoint-matched Hubbard windows, #253 was largest at +1.99 paired standard errors. These exploratory comparisons use different warm-ups and cannot substitute for a within-run gate on production draws.

## Saved #344 windows

I converted the 2,048 saved replay totals in followup/344-window-{16,4096}.csv to per-site values by dividing by 512. This reanalysis uses stored energies without executing the submitted model. For each chain, subtract the mean after 4,096 sweeps from the mean after 16 sweeps, using 64 draws each. The mean of 16 differences is **+0.01118187 ± 0.00376981** per site, using the chain standard deviation divided by four. Omitting any single chain leaves +0.00924586 to +0.01204843. Using the original sampler totals gives +0.01118188. The early-window difference survives both checks. The saved diagnostic windows were selected after an earlier slow start, so their size cannot be extrapolated to a full production average.

On the early window alone the standard MSER test fails at cut 25, fraction 41.7%, z 3.041. The corresponding late cut is five, fraction 8.3%, z 2.222. The new advisory paired contrasts for halves, Geweke and MSER give (3.052, 3.035, 3.074) early and (1.244, 1.583, 2.027) late. Neither exceeds the conservative 16-chain cutoff 4.125. A simple three-sigma rule would overstate the new gate’s impact.

## HEG historical controls, independent of twists

All 110 referenced first-sampler scorecards matched the file SHA-256 in followup/burn_lengths.csv. Only 76 across 38 pairs also matched the frozen checkpoint by PR, instance and weight digest. **48 runs on 24 checkpoints** would have continued warm-up at the archived final step under the step-dependent follow-up rule. The threshold can move during adaptation. This comparison establishes a stopping-rule difference only.

All 38 pairs used the first variant twice according to followup/accelerated.csv. The 36 historically verified pairs lack independent second-variant evidence. Of the other two, **#98** already disagreed by 3.1 sigma with both Hill estimates below two and **#156** already had two unqualified runs. Both are in the shorter-warm-up set. No change of outcome is attributed to the new gates. As a control, followup/production.csv reports agreement on all 18 matching corrected-kernel replays for nine checkpoints. Four deliberate old-kernel comparisons on #39 and #249 disagree.

## What the saved evidence cannot decide

Across 141 HEG scorecards, including superseded and unmatched cards, 134 qualified, all had positive sigma and variance, and the maximum of the three saved errors reproduced sigma_total within 1e−12 relative tolerance. All report budget termination and zero maximum imaginary part. There is no demonstrated cap overrun, lost imaginary variance or sigma arithmetic discrepancy in these fields. Most lattice logs omit these fields. Only seven expose imag_max, with 15 values up to 1.6e−13. No historical time cap can be inferred from wall time alone. Reported diagnostics cannot recover discarded imaginary samples, a cap deadline, full chain covariance, or a degenerate contrast hidden by legacy zero handling. Full adjudication requires saved complex draws in chain order, budgets, stop metadata, and independent sampler reruns with the frozen inputs.

Run [verify_audit.py](verify_audit.py) for the inventory, influence lower bounds and signed #344 window comparison using [archived diagnostics](../followup/README.md). The log and scorecard inspection above used the frozen PR histories and original archive. This offline check does not recover missing draws or reproduce the complete log inspection. No live measurement or score was altered.
