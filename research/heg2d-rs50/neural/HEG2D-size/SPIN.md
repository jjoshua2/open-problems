# A one-dimensional response of the separate electron energy costs

[Analytic kernel and finite changes](SHELL.md) · [Prediction code](charge_response.py) · [Earlier width study](WIDTH.md) · [Earlier cusp tests](WAVES.md)

The best result is a reduction from eight independent charge perturbations to one scalar. In the tested spin and density range, the scalar almost entirely redistributes cost between motion and amplitude. That helps explain why the interaction travels so well even when the individual costs move substantially. The initial absolute costs still require more information.

We made five new small ensembles in three stages. All use the same 26-electron balanced source at 30 with the existing single radial compensation. For a given size and radius, keep **all** balanced coefficients fixed and change the populations, occupied disks and spin labels. We can now separate the effect of changing spin from changing the transfer prescription. These are internal variational calculations on periodic square Gamma cells. All energies below are µHa per electron. Positive gains lower energy. Errors are estimated sampling SE.

Write $E_{ij}$ for the original spectral trial at motion $(1+i)/2$ and amplitude $(1+j)/2$. Then $M=E_{00}-E_{10}$, $A=E_{00}-E_{01}$, $G=E_{00}-E_{11}$ and $I=G-M-A$. These are differences within a particular variational family. The separate flat-profile gains use the reciprocal trial with radial quarter correction and original nodes.

## The density test that separated two equations

[Pre-draw commitment](https://github.com/jjoshua2/open-problems/commit/782cacc15695257122bc52065a0896eec8f1bbc6) · [Forecast](spin14_forecast.json) · [Outcomes](radius14/outcomes.json) · [Source uncertainty](spin26/uncertainty.json)

For 25 up, 1 down we transported individual costs from radius 22 to 14. Let $C=(M,A,I)$, $r_0=22$, and a dot denote a derivative in log radius measured at the source, including the change in the sampling weights. With $I_*(r)$ the earlier [equal-variance oscillator](WIDTH.md), first-order transport of the ratios gives

$$
\widehat C(r)=\frac{I_*(r)}{I_0}
\left[C_0+\log(r/r_0)\left(\dot C_0-\frac{\dot I_0}{I_0} C_0\right)\right].
$$

The ratio derivative uses the [normalized density path](corner_change.py). This uses one sampled reference and no destination fit. The alternative fixed spin fractions were chosen using earlier cells, then frozen for both the 50-electron and density tests.

| Radius 14 | Source derivative | Fixed spin fractions | Measured |
|---|---:|---:|---:|
| M | −25.74 ± 6.31 | −74.33 | −24.24 ± 6.40 |
| A | −52.86 ± 10.86 | 1.37 | −49.02 ± 5.46 |
| I | 97.28 | 97.28 | 99.64 ± 1.74 |
| G | 18.68 | 24.32 | 26.38 ± 9.80 |

The source-error column uses delete-chain uncertainty in the derivative forecast only. It excludes model uncertainty. The derivative forecast passed all three point tolerances (15, 15, 3). The fixed fractions missed both component tests by about 50 while getting their sum close. This is why fitting the total is insufficient.

For the same 25+1 input the measured local exponent was 1.240 ± .048 at 22 and 1.242 ± .038 at 14. At 13+13 and 22 it was 1.389 ± .048. The same apparent scale of I can conceal a different local slope. The empirical 4/3 exponent remains a useful approximation with no universal derivation here.

A [retrospective extension](spin_path.py) projects the ratio derivative onto $(1,-1,0)$ before extrapolating. Across 13 directed transfers within earlier normalized 29- and 37-electron series, the component mean absolute errors were as follows. Distinct directions can share data.

| Range in absolute log-radius change | Transfers | Constant source ratios | Full derivative | Projected derivative |
|---|---:|---:|---:|---:|
| Below .5 | 8 | 5.25 | 4.23 | 3.06 |
| At least .5 | 5 | 31.25 | 16.07 | 11.53 |

[Individual failures](spin26/path.json) include a roughly 30 error on M from 25 to 8 even after projection. Applying the projection after seeing the 14 result gives −23.17 and −50.28. The projected version needs its own prospective density test.

## Resolving spin at fixed density

[First lock](https://github.com/jjoshua2/open-problems/commit/009794a21a6d172ba88d2c8dbeb410cae986043b) · [All 26-electron decisions](spin26/tests.json) · [Second lock](https://github.com/jjoshua2/open-problems/commit/bae75d71d28a32f975bf1a6869122b6c6131931a) · [50-electron results](spin26/outer_results.json)

| Populations at 22 | M | A | I | G |
|---|---:|---:|---:|---:|
| 13 + 13 | −1.95 ± 2.76 | −24.52 ± 2.58 | 52.18 ± .81 | 25.71 ± 3.87 |
| 21 + 5 | −19.80 ± 2.61 | −20.37 ± 2.70 | 53.55 ± .98 | 13.38 ± 4.46 |
| 25 + 1 | −37.06 ± 2.68 | −3.63 ± 3.39 | 53.88 ± .86 | 13.20 ± 5.13 |
| 25 + 25, earlier control | −5.94 ± 2.21 | −35.01 ± 2.78 | 52.12 ± .94 | 11.16 ± 4.25 |
| 45 + 5 | −29.30 ± 2.51 | −8.51 ± 4.25 | 55.64 ± 1.70 | 17.83 ± 7.16 |

The 26-electron checkpoint files are byte-identical. Changing 13+13 to 25+1 changed M by −35.11 ± 3.85 and A by +20.90 ± 4.26. The measured I difference was +1.70 ± 1.18. Varying spin changes the determinant as well as the pair channels. The near cancellation of a pure charge perturbation in [SHELL.md](SHELL.md) therefore explains only part of the spin effect.

### What failed

For spin labels $s_i=\pm1$, write the pair log amplitude as $U_c+s_i s_j U_s$ with $U_s=(u_{\parallel}-u_{\rm opposite})/2$. Replacing labels by their mean $\zeta$ gives a charge perturbation $\zeta^2 U_s$. This is a mean-field approximation. The fraction of pairs at finite N and exchange correlations require additional care. Subtract the change in ideal-shell RPA charge coefficient relative to the balanced gas. Call the result B, in the first eight normalized shells.

The [first prediction](spin_forecasts.json) replaced the gradient of $U_s$ by $g\,\nabla U_s$, with g from a spin-averaged HNC approximation on the balanced input. In spacing units this gives $-2\int z g(z)U_s'(z)J_1(qz)\,dz/q$. The transform at g=1 agrees with the direct Fourier integral. For 25+1 this predicted changes of −4.16 and +2.50 in M and A. Applying the bare eight-shell mismatch instead predicted −70.46 and +69.58. Both failed. The absolute forecasts anchored to the earlier 50 balanced observation passed one of six M,A tests at 26. All three I tests passed. The [two-component Gaussian](spin_matrix.py) uses a precision matrix $V=[O^{-2}+(8r/q^3)ee^T]^{1/2}$ with ideal spin structure factors on the diagonal of O and $e_\sigma=\sqrt{N_\sigma/N}$. Directly including the full radial spin term badly overprices high wave numbers. The [raw radial substitution](spin26/raw.json) also fails, sometimes by hundreds. The [starting-energy tilt split](spin_split.json) on earlier trials is estimator dependent and can include a change of sampling convention.

After these failures, the second lock used half B for the spin change and retained the balanced reference. It predicted M=−23.14 and A=−19.74 for 45+5. M passed, A missed the tolerance of 10. A secondary empirical rule

$$
M/I=-1/8-3\zeta^2/4,\qquad A/I=-5/8+3\zeta^2/4
$$

predicted −32.07 and −7.69, both passing. Spin reversal motivates even powers. The coefficients are empirical, and the subsequent density test above rejects assuming they are constant.

### A more successful controlled change

At fixed spin and nodes, **impose** the charge change $-B$ via a shift of $-B/N$ in the eight checkpoint coefficients. The finite-shell oscillator was much better at predicting this intervention than the uncontrolled spin effect. The first two forecasts used a change from B to 0 in the oscillator. The last two used the centered formula from [SHELL.md](SHELL.md).

| Cell | ΔM forecast → observed | ΔA forecast → observed | ΔI forecast → observed |
|---|---:|---:|---:|
| 21+5, 22 | 30.99 → 31.60 ± .66 | −28.87 → −26.91 ± 1.00 | −1.16 → −1.08 ± .30 |
| 25+1, 22 | 68.45 → 67.25 ± 1.18 | −67.39 → −57.47 ± 3.20 | −2.57 → −1.77 ± .55 |
| 45+5, 22 | 31.28 → 32.42 ± 1.21 | −26.28 → −29.81 ± 2.76 | −1.48 → −.67 ± .78 |
| 25+1, 14 | 110.07 → 109.00 ± 2.20 | −96.63 → −86.98 ± 2.62 | −3.02 → −2.46 ± .86 |

All twelve passed the declared tolerances of max(5,20% of forecast) for M,A and 3 for I. Errors in A can still exceed three SE. Changes in G by addition at 14 were 10.43 predicted and 19.56 ± 3.61 observed. Predicting a small residual remains difficult.

### Variational gains

Keeping both radial spin channels, the flat Gaussian source of [WAVES.md](WAVES.md) saved 2.89 ± .89, 3.65 ± .98, 5.53 ± .95 and 6.70 ± 2.26 vs H/3 in the four new radius-22 cells in table order. At 14 the saving was .52 ± .95, inconclusive. Adding one quarter of the imposed charge change on top of the flat profile gave another 3.41 ± 2.21 for 45+5. This was a locked positive sign chosen after the [26 sweep](spin26/mix.json), weak evidence for an energy gain. At 50 the larger .50, .75 and 1.0 flat-profile adjustments failed overlap. Rejected neutral and H/3 combinations are retained in the same file as the 50 test. No determinant patch enters these energy estimates.

## Replay and limitations

Run from this directory of the full branch in the [existing environment](MODES.md#replay).

~~~bash
bash replay_spin.sh
source env.sh
python - <<'PY'
from charge_response import susceptibility, cheapest, change
cell = '26_P_25_1_14'
matrix = susceptibility(cell)
shift = cheapest(cell, motion=1.)
print(change(cell, shift))
PY
~~~

Replay verifies inherited and new manifests, rebuilds forecasts and summaries from the saved samples, arms and derivative arrays, and checks archived validation records. In a disposable checkout bash regenerate_spin.sh rebuilds the new arrays and Cartesian and compression checks. Add --sample to repeat the five draws. Regeneration overwrites outputs and may change file hashes. Run the indicated scripts as separate processes to isolate the case registries. For 14 use [spin14_input.py](spin14_input.py). Before the first draw the source cutoff rounded one binary64 step above half the cell. We [capped it at the half-side](round14.md) before sampling, preserved both models and held all other coefficients, seeds, forecasts and assertions fixed.

The [26-electron](spin_protocol.md), [50-electron](spin50_lock.md) and [density](spin14_lock.md) protocols specify 24 independent chains per ensemble, alternating uniform and .14-compressed starts, 4800 warmup steps, stride 64 and 80 saved rows. No restarts. Require movement, ESS fraction ≥.15, peak chain mass ≤.25, split rank and folded R-hat ≤1.05, start and time discrepancies ≤3 combined SE and negative compression screens. Keep failed comparisons separate. The smallest new chain move acceptance exceeded .37. Paired errors use the larger of blocking and delete-chain jackknife. Nonlinear derivatives use chain jackknife. Screens are finite. This is one family of closed-shell states, with inherited fitted information in the determinant, Jastrow and motion weights.

Physical context includes [Gori-Giorgi et al. on spin-resolved correlations and the polarization-independent leading plasmon limit](https://arxiv.org/abs/cond-mat/0403050) and [Bulutay and Tanatar on spin-dependent HNC](https://doi.org/10.1103/PhysRevB.65.195116). Neither result implies the measured low rank of these variational energy derivatives. We use no fitted pair-distribution data from these papers.
