# When is a zero-mean adjustment worth its cost?

Use the original verifier for every score. The [experiment and reproduction commands](https://github.com/jjoshua2/verifier/tree/aa9747b1af3a441fe7fc2c73a6547f5c18ecfc88/experiments/controls) live outside the scoring code. No sampler, gate, card or sample budget changed.

**Transfer update.** The [trained square and fcc trials](../trained-gas/README.md#did-the-variance-reduction-transfer)
missed the twofold target on both checkpoints. The small free-gas result below remains a calibration.

## Decision

Retry the [older negative result](../../log/2026-12-25-X-zero-variance-controls-Devin.md) **only for a new state with a separate, timed pilot**. The simple periodic determinant passed. Neither six-electron trial met the twofold target after charging the pilot. Treat the controls as a way to check sampling and compare small changes. Never use an adjusted estimate to dismiss bad mixing, shrink an entry error bar or promote a record.

| State and data | Raw variance / adjusted variance | Efficiency excluding pilot | Efficiency including pilot | Largest absolute paired shift in SE |
|---|---:|---:|---:|---:|
| [3D gas, 7+7, simple cubic at rs 40](gas60.json) | 3.87–4.48 | 3.64–4.15 | 2.54–2.86 | 1.41 |
| [6-electron dot, ω = 1](qd60-1.json) | 1.14–1.25 | 1.11–1.23 | 0.45–0.56 | 1.25 |
| [6-electron dot, ω = 0.1](qd60-2.json) | 1.80–2.15 | 1.76–2.13 | 0.93–1.28 | 1.26 |
| [2-electron unit trap, α = 0.94](qd60-0.json) | 2.23–2.92 million | 2.22–2.89 million | 0.95–1.19 million | 2.46 |

The two-electron case is deliberately close to an analytic solution. Dilation nearly cancels its Gaussian error. Its variance ratio cannot be extrapolated to larger systems or translated into a million-fold wall-clock speedup. The four adjusted estimates are within 1.33 SE of the [independently integrated trial expectation](../qdot/README.md#independent-calibration) of 3.00497621789628. The gas estimates are within 1.20 SE of −0.01215889293091 Ha/e, computed independently by the finite-cell exchange formula. The gas test has no trained Jastrow or backflow.

## What was measured

The estimator adds a linear combination of vector-field divergences and wavefunction gradient terms whose expectation is zero for these boundary conditions. Fit slopes only on separate pilot draws. Apply to uncentered controls on every held-out sample and report the paired shift as well as both SEs. The JSON records slopes, seeds, timings, largest centered deviations, calibration when available, score warnings for dots and the raw result. Efficiency is the ratio of time times estimated variance of the mean, before versus after. The last cost column charges the entire pilot to each individual holdout. These are short experiments on a shared Xeon host. Elapsed time includes setup and the extra derivative pass. Ratios across seeds are ranges, not confidence intervals.

- Dots use the same in-process trial functions as the verifier tests or the two-electron control, CPU float64, JAX, 512 chains × 32 steps in each pilot and 512 × 128 per holdout. Four seeds alternate all-electron reverse derivatives and one-electron signed differences. Burn is 4,000 except for one-electron moves on six electrons, where it is 6,000. Thin 50, chunk 512. Chain means account for correlation within a chain. Shared step tuning and short trajectories still warrant caution. The original score SE is separate. Both six-electron pilots warned on kinetic estimators. Holdouts 290111 and 290123 warned on thermalisation. The controls do not repair those warnings.
- The gas uses 2,048 independent projected determinant draws for fitting and two sets of 8,192 independent draws for evaluation. The energy uses the verifier's Ewald potential and constant determinant kinetic term. The fields vanish before wrapping, with a bounded radial contact field in three dimensions. Its divergence is singular. Do not copy it into two dimensions.
- The [attempt log](../../log/2026-12-29-X-continuum-control-cost-Codex.md) distinguishes pilots, tests and exact comparisons. A useful next test would freeze these periodic features on a trained, small cubic gas and measure both sampler costs including the gradients. Require a separate benchmark on a different cell before considering any default change.
