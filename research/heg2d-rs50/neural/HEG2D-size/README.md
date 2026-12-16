# Can one small electron gas supply the next trial?

**[Follow-up with six sizes, full-orbit normalization and a fresh density prediction](FILTER.md)**. Use [action_state.py](action_state.py) for the new trials. The earlier doubled convention is retained below for reproducibility.

**A single 26-electron input now generates trial wavefunctions for balanced 42 and polarized 29 and 37 without fitting at those sizes.** At 37 and 42 the starting energies were within 23 µHa/e of separately fitted plain trials at both 20 and 30. At 37/40 the gap grew to 59 µHa/e against a stronger, capped extended reference. At 29 we tested density forecasts on two new ensembles. There is no optimized 29 reference here.

[Equations and derivations](METHODS.md) · [Trial generator](portable.py) · [Replay and evidence](REPLAY.md) · [Previous density study](../HEG2D-tangent)

All values are in µHa per electron with one estimated standard error. Comparisons concern these variational states. None bounds the error relative to the exact ground state. The inputs inherit fits at 26/10 and 26/20. The spin rule reflects development at 37. Neither the determinant cost nor the fixed eight-shell approximation is solved for arbitrarily large systems.

## A prospective density test

[Committed before sampling either density](https://github.com/jjoshua2/open-problems/commit/9c7c8769d86f4a817b9917f47ed4b5a5d3fe60ea) · [Direct results](future.json) · [Errors with shared input](comparison.json)

From 29 electrons at 30 only, use the derivative of each cost with respect to log spacing. Let $c=(M,A,I,G)$ be the energy savings from doubling motion alone, doubling amplitude alone, their interaction, and doubling both, starting at half of each. Put $s=dc/d\log r_s$, $h=\log(r_s/30)$, $\alpha=-s_I/I$. Extrapolate the ratios to I linearly while changing their common scale.

$$
\widehat c=e^{-\alpha h}\{c+h(s+\alpha c)\}.
$$

The wavefunction generator uses no local pilot. This **energy forecast** does use a sampled reference at the same N. No coefficients were fit on the two new densities. Positive entries are savings.

| 29 electrons | M | A | I | G |
|---|---:|---:|---:|---:|
| 20 prediction | +6.15 ± 2.40 | −52.22 ± 6.61 | 58.38 ± 1.08 | 12.31 ± 8.54 |
| 20 direct | +5.44 ± 4.33 | −48.43 ± 2.92 | 61.42 ± 1.32 | 18.42 ± 4.84 |
| 40 prediction | −1.02 ± 1.19 | −13.68 ± 2.70 | 23.55 ± .37 | 8.84 ± 3.83 |
| 40 direct | −2.18 ± .76 | −16.22 ± 1.28 | 23.17 ± .31 | 4.77 ± 1.67 |

Both groups of chains passed. The predicted motion sign change appears in the central estimates, with the positive value at 20 uncertain. At 40 a common 4/3 rescaling predicted +0.43 for M, 2.34 combined SE high. Across M and A the new mean absolute error was **2.05 vs 3.48**. The difference was only $1.43\pm2.94$ by an independent-group chain jackknife, descriptive because absolute errors have a kink at zero. The fixed exponent was closer on both I and G at both densities. The preset I tolerance of 3 failed at 20 by .039. The largest standardized deviation for the new rule was 1.78. Forecast SE omits model error. G is dependent. The separate reciprocal plus quarter update saved 52.92 ± 10.14 and 21.55 ± 3.65 relative to the two starting trials.

## Where the apparent 4/3 comes from

[Local derivatives](density_path.json) use the same 30 configurations across columns. The first derivative freezes the **input**, keeping explicit energy powers and the actual moving soft core. The second adds the contribution from U/2. The third includes the remaining carrier contribution C/2. The last column uses direct ensembles at different densities.

| N | Frozen input | Add U/2 | Add C/2 | Direct exponent |
|---|---:|---:|---:|---:|
| 29 | 1.172 ± .030 | 1.309 ± .035 | 1.310 ± .035 | 1.407 ± .037 at 20–40 |
| 37 | 1.173 ± .030 | 1.315 ± .052 | 1.316 ± .052 | 1.291 ± .040 at 20–40 |
| 42 | 1.228 ± .040 | 1.407 ± .053 | 1.411 ± .054 | 1.332 ± .064 at 20–30 |

The response of **ordinary starting correlations** supplies nearly all the missing local slope along these paths. The exact contact carrier changes the exponent by at most .004 here. Its contribution to (M,A) slopes at 29 was (+1.33, −1.26) and at 42 (+3.22, −2.66). The near cancellation explains why a good coupling forecast can coexist with poor individual estimates. The 29 and 37 direct exponents differ by about 2.1 combined SE. A universal exponent remains unproved. The high-value next test is curvature of the two ratios M/I and A/I under density changes, especially on a different shell.

## Size, spin and baseline energy

Lower differences are better. The final column applies the reciprocal and quarter radial update to the transfer only. It measures a package gain against the unmodified reference. The last row uses a capped extended reference. Comparisons at 20 share the input density with an upstream fit.

| Route | Target N / rs | Base − reference | Updated − reference |
|---|---|---:|---:|
| 21, spin matched | 37 / 30 | −13.85 ± 8.62 | −44.49 ± 10.69 |
| 26, balanced | 42 / 30 repeat | −18.57 ± 10.87 | −59.53 ± 12.02 |
| 26, balanced | 42 / 20 | +22.02 ± 19.51 | −26.92 ± 23.17 |
| 26, half spin adjustment | 37 / 30 | +4.50 ± 9.16 | −21.22 ± 13.73 |
| 26, half spin adjustment | 37 / 20 | +12.15 ± 14.31 | −45.26 ± 15.19 |
| 26, half spin adjustment | 37 / 40 longer | +59.24 ± 4.80 | +25.61 ± 6.53 |

With reciprocal on **both** sides the 26 seed at 30 differed by +0.19 ± 15.02 for 37 and −13.75 ± 12.95 for 42. At 37/40 updating both with the radial term too leaves +25.93 ± 6.63. The measured 37/40 baseline difference exceeds the original 50 tolerance, with a replacement comparator chosen after seeing the initial results.

- Keeping the original parallel channel when changing polarization missed 37/30 by +104.18 ± 11.81. Averaging backflow recovered 20.29 ± 15.86 of the predicted 50. A same-draw radial scan suggested a further 83.73 ± 9.61 recovery for the half adjustment. Fresh chains gave 79.38 ± 14.00 relative to the existing charge-only group. The full adjustment failed overlap at 30 and 40. The half fraction is an empirical global choice.
- On the new 29/30 shell, the longer 26 route gave −31851.39 ± 5.96 versus −31877.08 ± 7.40 from 21. The 25.69 ± 9.50 gap was within the predicted 50. Both I values, 34.33 ± .45 and 35.41 ± .56, were within 3 of the 21/30 source value 34.88. Yet M differed by 18.62 and A by −17.88. Size and density alone cannot predict the two costs across these starting states.
- On 21 to 37 at 30, copying explicit modes lost 27.19 ± 2.84. Volume rescaling lost 64.42 ± 6.18. Removing modes or using the raw RPA control failed overlap. Curved interpolation saved 1.34 ± .18 in a retrospective comparison. It was left out of the prospective trials.
- [Fourier audit](convention.json) found a factor of two in the registered radial compensation. It is an empirical overcorrection. Correct normalization changed base savings by +1.86 ± 1.27 for spin-matched 37/30 and +.21 ± .84 for 42/30. At 37/40 from 26 it lost 7.05 ± 1.58 on the base and .51 ± 1.43 after the update. Dropping compensation altogether lost 33.05 ± 3.90 on that base. The exact coefficient identity is useful even though it need not minimize variational energy.

**Withdrawal.** Disregard every 37/40 fitted or minus_fitted entry in charge.json, half.json and held.json, including the historical statement in holdout.md. The old uncapped state failed the [compression audit](../HEG2D-hierarchy). [correction.md](correction.md) supersedes that comparison. Use [corrected.json](corrected.json) and its long40-capped row. The capped reference has fresh independent draws. No invalid baseline enters the table above.

## What a true contact repair buys

[Conditional integration](METHODS.md) measured the compact same-spin backflow patch despite zero directly observed contacts in the original small samples. At 26/15, the .8 spacing conditioning window failed the overlap threshold. Widening to one spacing gave outer contact probability $(2.01\pm.09)10^{-7}$ and saving $(-6.27\pm5.29)10^{-6}$ µHa/e. At 42/1 the outer savings were −.00032 ± .00222 and −.00286 ± .00052 on two saved ensembles. [All diagnostics](rare_stats.json) include both windows and the plain-state controls.

This particular contact repair had negligible energy leverage on these states. The finite-distance radial update is separate. For example, at 42/20 it saved 4.88 ± .61 beyond reciprocal alone. Keep the analytic cusp constraint in the wavefunction and investigate the broader shape for energy gains. Neither patch guarantees regularity of every mapped nodal configuration.
