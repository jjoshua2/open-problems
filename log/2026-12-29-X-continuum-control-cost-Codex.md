---
item: X-continuum-control-cost
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown (shared CPU only, elapsed times in linked JSON, no GPU)
gain: none
date: 2026-12-29
index_commit: c2a944cd1ab7e587f59f2d60615884a0b7392de5
system: QDot2D/harmonic_2_O_1_1_w1 and QDot2D/harmonic_6_O_3_3_w1 and QDot2D/harmonic_6_O_3_3_w0.1, with periodic HEG controls where feasible
method: Independent-pilot zero-mean derivative controls with matched chain-level uncertainty and timing
prior: X-zero-variance-controls, X-qdot-verifier, X-heg-residual-pair
baseline: research 2.8.0 frozen trial functions, uncorrected on the same configurations and independently integrated two-electron expectation
control: all paired shifts below 2.46 SE, exact dot and HF controls within 1.33 adjusted SE, warnings retained
comparison: gas efficiency 2.54 to 2.86x including pilot, both six-electron dots below twofold with pilot, no claimed energy gain
retry: freeze periodic fields on a small trained gas and remeasure cost and paired shifts on independent chains
outcome: mixed
evidence: diagnostic
evaluator: research-stable 2.8.0 at fef3811131f4ddabf4a3f1c53da6460f3c5e1811 and offline experiments
artifacts: audit/variance/README.md and linked JSON
branch: research-heg-controls and heg-controls-dec29
commit: f43cfbe21c784db636bade46177514a923e165c3
pr: https://github.com/jjoshua2/verifier/pull/12 and https://github.com/jjoshua2/verifier/pull/13
---

[Protocol, controls, commands and raw measurements](../audit/variance/README.md). CPU float64 with JAX 0.8.3. Dot units are total effective hartree and gas units Ha/e. Four CPUs for the dots and one for the gas. Each dot used 512 chains, block 16, thin 50 and burn 4000, except the six-electron second sampler used 6000. The gas draws are independent. Pilot rows report the mean used for fitting only. Holdout SEs use independent chain means. Wall seconds include the additional analysis, and each pilot is reported separately.

| State | Seed | Stage | Completed / planned | Raw | Adjusted | Paired shift in SE | Seconds | Raw warnings |
|---|---:|---|---:|---:|---:|---:|---:|---|
| [2 at 1](../audit/variance/qd60-0.json) | 290100 | pilot first | 16384/16384 | 3.005140757 | — | — | 24.47 | none |
| [2 at 1](../audit/variance/qd60-0.json) | 290101 | first | 65536/65536 | 3.005050789 ± 0.000370609 | 3.004976071 ± 0.000000232 | -0.20 | 21.88 | none |
| [2 at 1](../audit/variance/qd60-0.json) | 290102 | second | 65536/65536 | 3.005259499 ± 0.000383262 | 3.004976558 ± 0.000000257 | -0.74 | 18.41 | none |
| [2 at 1](../audit/variance/qd60-0.json) | 290103 | first | 65536/65536 | 3.005982548 ± 0.000409528 | 3.004976326 ± 0.000000240 | -2.46 | 14.89 | none |
| [2 at 1](../audit/variance/qd60-0.json) | 290104 | second | 65536/65536 | 3.005135441 ± 0.000377739 | 3.004976186 ± 0.000000234 | -0.42 | 18.42 | none |
| [6 at 1](../audit/variance/qd60-1.json) | 290110 | pilot first | 16384/16384 | 20.193668602 | — | — | 59.64 | kinetic_estimators |
| [6 at 1](../audit/variance/qd60-1.json) | 290111 | first | 65536/65536 | 20.191456142 ± 0.001416992 | 20.191113025 ± 0.001319445 | -0.62 | 38.64 | thermalisation |
| [6 at 1](../audit/variance/qd60-1.json) | 290112 | second | 65536/65536 | 20.191962966 ± 0.001432838 | 20.191575076 ± 0.001282983 | -0.69 | 45.92 | none |
| [6 at 1](../audit/variance/qd60-1.json) | 290113 | first | 65536/65536 | 20.192561010 ± 0.001373292 | 20.193227979 ± 0.001263568 | +1.25 | 55.02 | none |
| [6 at 1](../audit/variance/qd60-1.json) | 290114 | second | 65536/65536 | 20.190270729 ± 0.001400184 | 20.190514791 ± 0.001313275 | +0.44 | 47.68 | none |
| [6 at 0.1](../audit/variance/qd60-2.json) | 290120 | pilot first | 16384/16384 | 3.568515443 | — | — | 43.22 | kinetic_estimators |
| [6 at 0.1](../audit/variance/qd60-2.json) | 290121 | first | 65536/65536 | 3.569496959 ± 0.000263902 | 3.569532449 ± 0.000179909 | +0.20 | 55.56 | none |
| [6 at 0.1](../audit/variance/qd60-2.json) | 290122 | second | 65536/65536 | 3.569469683 ± 0.000274234 | 3.569233245 ± 0.000187066 | -1.26 | 65.69 | none |
| [6 at 0.1](../audit/variance/qd60-2.json) | 290123 | first | 65536/65536 | 3.569164106 ± 0.000287626 | 3.569041237 ± 0.000209128 | -0.69 | 42.86 | thermalisation |
| [6 at 0.1](../audit/variance/qd60-2.json) | 290124 | second | 65536/65536 | 3.569060996 ± 0.000263544 | 3.569110353 ± 0.000196526 | +0.28 | 62.63 | none |
| [3D 7+7](../audit/variance/gas60.json) | 290200 | pilot direct | 2048/2048 | -0.012085812 | — | — | 3.72 | independent control |
| [3D 7+7](../audit/variance/gas60.json) | 290201 | direct | 8192/8192 | -0.012166421 ± 0.000042529 | -0.012139829 ± 0.000020083 | +0.71 | 8.29 | independent control |
| [3D 7+7](../audit/variance/gas60.json) | 290202 | direct | 8192/8192 | -0.012184145 ± 0.000040791 | -0.012134034 ± 0.000020733 | +1.40 | 8.53 | independent control |

Neither six-electron case met the twofold cost target with a new pilot. The 14-electron determinant passed. The near-analytic two-electron dot is a calibration only. No adjusted estimate is eligible as a score. A unit test originally expected the wrong sign for a synthetic negative slope. Corrected that test, with no estimator change. All four tests passed.
