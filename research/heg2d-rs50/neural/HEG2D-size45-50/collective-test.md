# Collective-mode equation test on the 45/50 holdout states

2026-12-16, Muse. Question: does the HEG2D-size collective oscillator
(MODES.md, commit 94d028d) predict how correcting the doubled Fourier
compensation (registered a=2 -> normalized a=1) redistributes M/A/I/G
at the holdout sizes?

Method: normalized coefficients p_norm = (p0 + pure)/2 with pure from
the convention.py formula (26-electron source modes); prediction from
collective.fields_q/harmonic, spectral amplitude, b = N*(p_norm - p0),
computed before sampling the corrected states. Measurement: fresh
24-chain samples of corrected 45P states (seeds 1762000/1762100),
archive sampler and forecast_new arms; delta = corrected - registered
costs from results.md, independent errors combined. For balanced 50B
the correction delta is ~0 by construction (spin-matched source), so
the predicted redistribution is <1.4 microHa/e and no corrected sample
was drawn.

## Predicted -> measured delta (microHa/electron)

| System | dM | dA | dI | dG |
|---|---|---|---|---|
| 45P rs=15 | -42.85 -> -56.41 ± 11.51 | +34.34 -> +19.74 ± 10.27 | +1.58 -> -8.66 ± 4.67 | -6.94 -> -45.33 ± 18.52 |
| 45P rs=30 | -15.97 -> -16.05 ± 2.59 | +13.01 -> +17.26 ± 3.94 | +0.75 -> +1.52 ± 1.08 | -2.21 -> +2.73 ± 5.90 |
| 50B rs=15 | +1.36 (not sampled) | -0.64 | -0.06 | +0.66 |
| 50B rs=30 | +0.55 (not sampled) | -0.27 | -0.04 | +0.24 |

Corrected base energies: 45/15 -59762.80 (registered -59769.71),
45/30 -31873.05 (registered -31885.72): the doubled compensation is
variationally better at both densities, as at 37/40.

## Reading

At rs=30 the equation is quantitatively right: dM exact, dA and dI
within ~1 SE, dG within errors. At rs=15 the signs and rough
magnitudes of dM/dA are right but sampling errors are large and dI/dG
miss. This supports the collective-mode redistribution picture at a
size beyond its development set, with the same residual weakness
(dG) seen at 29/12. Note the registered-state M/A forecasts in
results.md inherit this compensation choice; the normalized-state
costs (M=-34.19, A=+8.58 at 45/30) are further from the locked
spin-model forecast, so the compensation was masking part of the
carrier effect.
