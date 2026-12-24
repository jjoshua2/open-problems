# O-47 final (2026-12-24 ~02:25 ET): preimage rescoring, corrected endpoints, kinetic balance

## Preimage rescoring
`o47/o47_rescore_preimage.py` finished all six runs at stride 2 with the jet evaluated at the stepwise preimage of each physical sample p (inverse residual <= 9e-16): all_uniform 167 blocks, all_compressed 166, single uniform/compressed 29 each, mala18 uniform/compressed 57 each. Outputs: `o47/runs/<run>/scores_pre_s2.npz`. No job was killed.

## Corrected endpoints (`o47/o47_endpoints_pre.py 2 scores_pre`, tables in `o47/o47_endpoints_scores_pre_s2.txt` / `.json`)
Marginal increments, reference minus candidate, uHa/e, pooled over starts:

| family (blocks, burn) | shape_dual - shape | eb_dual - eb | shape_solo - shape |
|---|---:|---:|---:|
| all (167/166, 20) | +0.123 ± 0.044 | +0.121 ± 0.050 | +0.151 ± 0.043 |
| single (29/29, 3) | +0.103 ± 0.099 | +0.084 ± 0.111 | +0.258 ± 0.081 |
| mala18 (57/57, 11) | +0.068 ± 0.130 | +0.079 ± 0.130 | +0.138 ± 0.066 |
| inverse-variance, all three | +0.115 ± 0.039 | +0.111 ± 0.043 | +0.165 ± 0.033 |

Start split (compressed minus uniform):
- all: shape_dual-shape -0.020 ± 0.089 (z -0.23); eb_dual-eb +0.061 ± 0.105 (z +0.58); shape_solo-shape +0.009 ± 0.090.
- single: +0.101 ± 0.203 (z +0.50); +0.054 ± 0.224 (z +0.24); -0.022 ± 0.142.
- mala18: -0.308 ± 0.268 (z -1.15); -0.270 ± 0.278 (z -0.97); +0.029 ± 0.139.

Split R-hat: all within start log|psi| 1.024/1.030, E_shape 1.007/1.014, cross-start log|psi| 1.028, E_shape 1.011. single within 1.012/1.005, cross 1.010. mala18 within log|psi| 1.074/1.110, E_shape 1.046/1.060, cross-start log|psi| 1.090, E_shape 1.052 (still not fully mixed).

Per start, shape_dual-shape: all uniform +0.139 ± 0.067, all compressed +0.118 ± 0.060; single uniform +0.053 ± 0.111, single compressed +0.154 ± 0.170; mala18 uniform +0.228 ± 0.229, mala18 compressed -0.080 ± 0.139.
Other pooled savings (all): shape-base +1.259 ± 0.213, shape_dual-base +1.382 ± 0.233, eb-base +1.977 ± 0.361, eb_dual-base +2.098 ± 0.362, eb-shape +0.718 ± 0.362.
Absolute pooled energies (all), uHa/e: base -19814.22 ± 2.46, shape -19815.48 ± 2.36, shape_dual -19815.60 ± 2.36, eb -19816.20 ± 2.53, eb_dual -19816.32 ± 2.54.

The earlier +0.603 ± 0.100 / +0.635 ± 0.111 (all pooled) came from scores evaluated at flow(p) and is superseded.

Comparison with the archived longer-warmup check (-0.028 ± 0.120 over ten, -0.030 ± 0.120 over 91): all-family differences are +0.151 ± 0.128 (1.2 SE) and +0.151 ± 0.130 (1.2 SE). Consistent within errors.

## Kinetic balance (direct derivatives at p, reweighted to each arm)
Direct autodiff T_lap and T_grad of adjust_state.model, on equilibrated blocks >= 30, record stride 5 (2 records x 8 chains per block).
- `o47/o47_kinetic_equil.py` (forward-over-reverse jvp): all_uniform blocks 30 and 34 (32 configs); ~660 s per block under box load ~25-34.
- `o47/o47_kinetic_equil_fd.py` (central finite differences, Richardson h = 0.02, 0.01): all_compressed block 30 (16 configs). Agrees with the jvp values on all_uniform block 30 to <= 6e-7 Hartree in T_lap (<= 0.03 uHa/e) and <= 1.4e-11 in T_grad.
- Not included: all_uniform block 30 from the FD run (duplicate of the jvp block). Early blocks 0-2 (`kinetic_s10.npz`) are unequilibrated and not used.

Pooled 48 configs (`o47/o47_kinetic_paired.py`, chain-jackknife SE), <T_lap - T_grad> reweighted to each arm, uHa/e:
base -104.4 ± 90.7; shape -119.0 ± 95.6; shape_dual -111.2 ± 94.4; eb -115.5 ± 124.0; eb_dual -106.2 ± 121.2; shape_solo -114.9 ± 95.5.
Paired arm differences of the imbalance: shape_dual-shape +7.7 ± 4.8; eb_dual-eb +9.3 ± 6.8; shape_solo-shape +4.0 ± 3.2; shape-base -14.6 ± 8.5; eb-base -11.1 ± 40.0.
The per-arm imbalance is consistent with zero within ~1.1-1.3 SE, but the uncertainty (~100 uHa/e) is far larger than the ~0.12 uHa/e increments, so this check neither confirms nor excludes a bias at that scale. The paired differences show the arms share most of the per-configuration imbalance.

## Reading
With the corrected preimage scores the direct-sampling increments are small and positive: +0.123 ± 0.044 over the ten-term refit and +0.121 ± 0.050 over the 91-weight refit in the well-mixed all-electron family (2.8 and 2.4 SE), with no start split (|z| < 0.6). The single family agrees in sign and size but is only ~1 SE from zero; mala18 agrees in sign, is within 1 SE of zero and is not fully mixed. All are consistent with the archived longer-warmup check within ~1.2 SE. By the claim's criteria (positive by > 2 SE, agrees between families, no start split, mixed starts) the all-electron family meets them, the other families are consistent but not independently significant, and the result does not contradict the archived check. The kinetic-balance check is too noisy to be decisive.
