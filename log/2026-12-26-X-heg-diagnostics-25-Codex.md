---
item: X-heg-diagnostics-25
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: unknown
gain: none verified
date: 2026-12-26
system: HEG2D/square_21_P_21_0_40 and HEG3D/sc_14_P_7_7_40
outcome: mixed
evidence: reweighted
branch: research-heg-residuals-25
commit: 809b0719e74d992357af650fd624a54896a3a578
pr: none
---

# HEG diagnostics and frozen amplitude tests at rs = 40

**Use [research-stable 2.5](https://github.com/jjoshua2/verifier/commit/72f650077b96f8098e1c9b7b81d57251ea45caa5)** for new research pairs.
The [command guide](../VERIFICATION.md#what-changed-in-25) and the
[research experiment](https://github.com/jjoshua2/open-problems/tree/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25)
include the evidence, limitations and exact inputs. No entry changed. No absolute record
is inferred from a paired improvement.

## What the verifier caught

A regression injects alternating ±1 µHa/e into recorded kinetic energies.
Their mean shift cancels and the existing gate passes. The advisory reports
1 µHa/e RMS and follows up on eight positions. Replaying that injection on the
[2D](https://github.com/jjoshua2/open-problems/blob/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25/evidence/390251-injection.json)
and [3D](https://github.com/jjoshua2/open-problems/blob/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25/evidence/510253-injection.json)
kinetic vectors gave the same result. Neither unaltered case triggered a
follow-up. Both ordinary kinetic checks
still run. The new diagnostics cannot override a pass or a failure.

For the 10-electron 2D Slater control, two 65,536-sample runs with seeds 5 and 6,
128 chains, 2,000 and 20,000 burn moves and chunk size 32 reproduced **every byte**
of all eight arrays retained by 2.4. Energy, uncertainty, status and all gates
matched. The only changed existing scorecard field was wall time. Both runs kept
the tail warning and had no new kinetic alert. See the
[control hashes](https://github.com/jjoshua2/open-problems/blob/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25/evidence/control.json).
Tests passed for 105 targeted verifier cases, 24 continuum cases and five launcher
cases. One additional opt-in full-pair test was skipped. The QMBL pin is unchanged.
The [diagnostic-only timings](https://github.com/jjoshua2/open-problems/blob/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25/evidence/bench-diag.json)
were 3.35 and 3.00 ms median CPU time for a clean 256-position report. Including
residuals on 2,048 retained draws took 305 and 311 ms. These exclude sampling
and the two required kinetic evaluations.

## What the state tests showed

I selected the indexed submissions [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39)
and [#51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51) to compare
a polarized 2D and a balanced 3D state at the same rs. The
[inputs](https://github.com/jjoshua2/open-problems/blob/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25/inputs.json)
pin both modules and checkpoints. #39 uses the capped refit starting with
`c66b5f4b`. #51 uses `b8724732`. These are specific submitted baselines.
An older energy with the same PR number can refer to another state.

On 256 spread positions per cell the native research kernels agreed with packaged
autodiff to within 1.67e−16 and 7.78e−16 Ha total. RMS disagreement between
autodiff and finite differences was 0.000259 and 0.000764 µHa/e. The 2D kernel
was from `ea71ce1ace96bb6ca8702ebbed02cd8bf25f66d9`. The 3D experiment extends that
commit's modes kernel to include extra backflow and both bispectra. The verifier
always runs the packaged module. The accelerated ensembles are separate.

Integration screens used 16 chains × 16 samples, 2,000 burn moves, 21 or 14 moves
per draw and chunk size 4. Both parents (390250 and 510250) passed nine physics
checks but **failed R-hat** and warned on chain count, ESS and modes.
The candidates passed the separate fixed-input probe (390256 and 510258).
The recommended [2D harmonic implementation](https://github.com/jjoshua2/open-problems/blob/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25/harmonics.py)
passed the probe and all nine physics checks on seed 390257, but failed R-hat
at 256 draws with the same three warnings as the parents. The direct-form
390255 run was stopped for cost after 22 minutes, and its same-seed repeat
was stopped during burn-in. Neither produced a scorecard.
The short runs cannot qualify the entries. The 2D parent screen preceded the final
optional triad column. The fixed-position reports use the released code.

## What to try next

In the 2D square, the first four density shells alone missed the useful direction.
Three waves with integer vectors (−5,0), (2,−4) and (3,4) sum to zero.
Even after removing the signal of the six individual powers, their orientation-averaged
three-electron correlation still predicted residual energy on a second seed.
The corresponding determinant-21 control did little after the same adjustment.
The charge-wave pattern is a finite-cell hypothesis. Test it at neighboring densities
and in a different cell shape before drawing a conclusion about crystalline order.

The [2D candidate](https://github.com/jjoshua2/open-problems/blob/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25/candidate.py)
keeps the original nodes, parameters and exchange signs. Its smooth bounded
correction uses six powers plus the distinct-particle triple. Fit and selection
used 390251 and 390252. Here and below, a positive gain means a lower candidate
energy in µHa/e. Both estimators use the same held-out configurations.

| 2D check | Draws | Gradient-cost gain | Direct local-energy gain |
|---|---:|---:|---:|
| Single-electron moves, 390253 | 98,304 | 0.409 ± 0.023 | 0.388 ± 0.074 |
| All-electron moves, 390254 | 98,304 | 0.457 ± 0.028 | 0.454 ± 0.091 |
| Pooled by draw count | 196,608 | **0.433 ± 0.018** | **0.421 ± 0.059** |

Both time halves and every leave-one-chain-out estimate favored the new state.
The capped seven-term refit gained 0.147 ± 0.009 over the original six-term fit.
The cap and coefficients also changed. The next priority is a fresh full pair
for this candidate, followed by the separate unchanged upstream check.

An [equivalent implementation](https://github.com/jjoshua2/open-problems/blob/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25/harmonics.py)
computes higher harmonics from two fundamental phases per electron. It made
the correction about three times faster and the full log-amplitude call
about 4% faster in a warmed CPU microbenchmark. No end-to-end speedup
is established. On the verifier's isolated export path, the same 64 batches of
16 positions took a median 7.739 seconds for the direct implementation and
0.332 for the recurrence. The largest complex log-wavefunction difference
was 7.11e−15. Use **harmonics.py with the original #39 params.npz** for
the next full pair. The parameter files for the parent and candidate are identical.
Record the state source hash too. Keep implementations separate within a pair.

In 3D, the simple spin-shell proposal failed to replicate. Two charge triples
and one charge-spin-spin triple repeated across discovery seeds 510253 and 510254.
The [3D candidate](https://github.com/jjoshua2/open-problems/blob/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25/candidate3.py)
gave gains of −0.034 ± 0.049, +0.074 ± 0.022, +0.029 ± 0.035 and +0.122 ± 0.031 on
510251, 510255, 510256 and 510257 respectively. The last two were follow-ups to
the first disagreement. The shorter 510251 trajectory used JAX moves. Its dense
Hessian evaluation was stopped for cost and its positions were replayed with the
checked native derivatives. Log-amplitude R-hat was 1.045 on that trajectory.

Across 143,360 held-out draws the nominal gain was 0.066 ± 0.015 using the
gradient cost, but run-to-run variability exceeded those within-run errors
(Q = 8.83 with 3 degrees of freedom). The direct gain was **0.062 ± 0.053**.
Treat this as inconclusive. Test the charge and mixed-spin terms separately
before a larger fit. No 3D record claim.

All quoted errors use independent chains as the units of replication. The
experiments use self-normalized ratios with common parent configurations.
The [per-seed files](https://github.com/jjoshua2/open-problems/tree/809b0719e74d992357af650fd624a54896a3a578/research/heg-residuals-25/evidence)
include weights, overlap, time splits, chain diagnostics, failed screens and
derivative checks. These comparisons neither replace a full verifier pair
nor change the evidence level of any submission.
