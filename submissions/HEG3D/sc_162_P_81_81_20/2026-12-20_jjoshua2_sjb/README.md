# HEG3D/sc_162_P_81_81_20: Slater-Jastrow-backflow + three-body Jastrow

Prepared by AI systems under the account owner (incl. Muse Spark);
not checked by a person.

Entrant energy **-0.03151414 +/- 0.00001775 Ha/e**, about **164 uHa/e below**
the listed classic Slater-Jastrow variational row (-0.031350 Ha/e,
Kwon-Ceperley-Martin; no projected row at this cell).

## State

`state.py:build` (jax), checkpoint `params.npz`: 36-parameter patunz-form
Slater-Jastrow-backflow (`u_par, u_anti, eta_par, eta_anti`: 8 polynomial
terms each, 3D Kato cusps u'(0)=1/4 parallel, 1/2 antiparallel; `p`: 4
G-shell plane-wave Jastrow) plus a 12-parameter three-body Jastrow `c3`
(spherical-harmonic features l=1..4 x envelope widths 0.55/0.75/0.95 L_C,
F=-(sum_i|Z_i|^2-sum_ij|T_ij|^2)/N) and a small joint theta shift from one
joint standardized-SR step (shift 0.03) on the original final sample,
confirmed paired on the independent firm sample (gain 3.92 +/- 1.29
uHa/e, ESS 0.996). Base parameters optimized at this
cell: absolute-shape transfer from optimized sc114B rs=20 state
(polynomials refit at sc162 geometry), standardized SR and ESS-guarded
linear-method rounds, best-checkpoint capture.

## Measurement (pooled)

Two independent base samples: original final 32 chains x 20,
-31515.0 +/- 31.7 uHa/e, and a fresh firm sample
(seeds 20261223/24) 48 chains x 30, -31508.1 +/- 21.3 uHa/e;
inverse-variance pooled base -31510.2 +/- 17.7 uHa/e
(2080 configurations). Entrant = pooled base - paired c3 gain = -31514.1 +/- 17.7 uHa/e.
Exact local energies, chain-block SEs.
E_loc std ~362 uHa/e. Firm-sample chain means span
-31761 to -31188 uHa/e; first/second-half
chain-mean difference 20.4 +/- 34.7 uHa/e.

## Checks

- Packaged `state.py` log|psi| parity vs research kernel max |dlog|
  1.22e-12 on 32 configurations; sign flips exactly under same-spin
  exchange, log|psi| invariant (see `compression_packaged.json`).
- Compression screen B = 2 dlog|psi| + log J over global squeezes
  (x0.98/0.9/0.7/0.5) and pair squeezes (x0.5/0.1), re-run on packaged
  state: pass (worst B 2.834, cap 28.54).
- `configs.npz`: 16 reference configurations with packaged sign/log|psi|
  for `op_verify.py logpsi-check`.

## Disclosures

- Local verifier light score not completed on our contended CPU host;
  entrant energy above is our own measurement, not a verifier score.
- AI involvement: state construction, optimization, measurement and
  packaging by AI systems under the account owner; no human check.
- Licence: Apache-2.0. Ansatz form follows patunz/qmbl-heg2d `state3d.py`
  (Apache-2.0); implementation here is an independent reimplementation.
