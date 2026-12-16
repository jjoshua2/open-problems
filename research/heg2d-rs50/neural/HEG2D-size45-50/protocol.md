# Locked size holdout: N=45 polarized, N=50 balanced

Locked 2026-12-16 by Muse (Muse Spark) at the account owner's direction,
before any sampling, fitting, or state construction at these sizes.
No coefficient from N=45 or N=50 enters. Square periodic closed shells at
Gamma: 45 polarized (shells to k^2=13), 50 balanced (25+25).

## Forecasts (microHa/electron, savings positive)

Definitions as in HEG2D-mixed: starting at half motion and half outer
spectral amplitude, M = double motion alone, A = double amplitude alone,
I = mixed contribution, G = M + A + I (four to eight steps, whole
wavefunction, spectral shape).

Model: spin-class regression M/I*, A/I* linear in sqrt(10/rs) from the
14 old plain cases (HEG2D-mixed predictions.json, coefficients recovered
exactly), I* = 150(10/rs)^(4/3); primary I from the crossover
253.198 x^(3/2)/(1+0.694804 sqrt(x)), x = 10/rs. The spin model is
size-independent by construction: that is the hypothesis under test.
Known weakness from HEG2D-tangent: M shows shell dependence and A was
biased high on first inputs; errors of several microHa/electron in M/A
would not by themselves falsify size independence of I.

| System | M | A | I (crossover) | I (4/3) | G (crossover) |
|---|---:|---:|---:|---:|---:|
| 45 polarized, rs=15 | -37.06 | -45.59 | 87.94 | 87.36 | 5.28 |
| 45 polarized, rs=30 | -12.44 | -18.53 | 34.78 | 34.67 | 3.80 |
| 50 balanced, rs=15 | 5.99 | -66.18 | 87.94 | 87.36 | 27.75 |
| 50 balanced, rs=30 | 4.57 | -26.49 | 34.78 | 34.67 | 12.86 |

Secondary expectation at rs=30 (nearest-size tangent values, not a fit):
reciprocal + quarter radial correction saves roughly 28 +/- 14 (45P,
from 37P) and 46 +/- 16 (50B, from 42B) microHa/electron against the
transferred starting state.

## Sampling protocol

Construct starting states by the HEG2D-tangent density-transfer equation
from the corresponding spin-class anchors (no target-size fitting), or
by the HEG2D-size cross-size construction; record which. 24 chains,
alternating uniform and 0.14-compressed starts, 2400 warmup moves, 80
retained rows at stride 32, seeds fixed before drawing. Require moving
chains, negative compression screens B_c, ESS >= 0.15, max chain weight
<= 0.25; flag split R-hat > 1.05 and initial-group/time splits above
three combined SE. Preserve failures; do not exclude cells after seeing
energies except by the pre-stated ESS/screen rules. Report M, A, I, G
with paired errors against this table, whatever the outcome.
