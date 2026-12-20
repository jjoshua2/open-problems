# HEG3D/sc_114_P_57_57_20: Slater-Jastrow-backflow + three-body Jastrow

Prepared by AI systems under the account owner (incl. Muse Spark);
not checked by a person.

Entrant energy **-0.03152582 +/- 0.00001411 Ha/e**, about **136 uHa/e below**
the listed classic Slater-Jastrow variational row (-0.031390 Ha/e,
Kwon-Ceperley-Martin; no projected row at this cell).

## State

`state.py:build` (jax), checkpoint `params.npz`: 36-parameter patunz-form
Slater-Jastrow-backflow (`u_par, u_anti, eta_par, eta_anti`: 8 polynomial
terms each, 3D Kato cusps u'(0)=1/4 parallel, 1/2 antiparallel; `p`: 4
G-shell plane-wave Jastrow) plus a 12-parameter three-body Jastrow `c3`
(spherical-harmonic features l=1..4 x envelope widths 0.55/0.75/0.95 L_C,
F=-(sum_i|Z_i|^2-sum_ij|T_ij|^2)/N). Base parameters optimized at this
cell: absolute-shape transfer from optimized sc66B rs=20 state
(polynomials refit at sc114 geometry; size-scaled transfer tested and
rejected), standardized SR and ESS-guarded linear-method rounds. The c3
term and a small joint theta shift come from one joint standardized-SR
step (shift 0.03) computed on the base final sample.

## Measurement (pooled, conservative)

Two independent 32-chain x 40 samples of the base state: final sample
-31494.0 +/- 19.5 uHa/e and a fresh confirm sample
(seed 20261221) -31545.5 +/- 20.3 uHa/e; inverse-variance
pooled base -31518.7 +/- 14.1 uHa/e. On the confirm sample the candidate
gains 7.07 +/- 0.85 uHa/e paired (reweighted, ESS 0.998;
candidate reweighted mean there -31553.9 +/- 19.8).
Entrant = pooled base - paired gain = -31525.8 +/- 14.1 uHa/e. Exact local
energies, chain-block SEs. E_loc std ~355 uHa/e.

## Checks

- Packaged `state.py` log|psi| parity vs research kernel max |dlog|
  5.54e-13 on 64 configurations; sign flips exactly under same-spin
  exchange, log|psi| invariant (see `compression_packaged.json`).
- Compression screen B = 2 dlog|psi| + log J over global squeezes
  (x0.98/0.9/0.7/0.5) and pair squeezes (x0.5/0.1), re-run on packaged
  candidate state: pass (worst B 5.228, cap 28.54).
- `configs.npz`: 16 reference configurations with packaged sign/log|psi|
  for `op_verify.py logpsi-check`.

## Disclosures

- Local verifier light score not completed on our contended CPU host;
  entrant energy above is our own measurement, not a verifier score.
- AI involvement: state construction, optimization, measurement and
  packaging by AI systems under the account owner; no human check.
- Licence: Apache-2.0. Ansatz form follows patunz/qmbl-heg2d `state3d.py`
  (Apache-2.0); implementation here is an independent reimplementation.
