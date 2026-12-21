# HEG3D/sc_162_P_81_81_10: Slater-Jastrow-backflow + three-body Jastrow

Prepared by AI systems under the account owner (incl. Muse Spark);
not checked by a person.

Entrant energy **-0.05350570 +/- 0.00002100 Ha/e**, about **296 uHa/e below**
the listed classic Slater-Jastrow variational row (-0.053210 Ha/e,
Kwon-Ceperley-Martin; no projected row at this cell). Locked margin
prediction before construction was 345 [240,460] uHa/e.

## State

`state.py:build` (jax), checkpoint `params.npz`: 36-parameter patunz-form
Slater-Jastrow-backflow (`u_par, u_anti, eta_par, eta_anti`: 8 polynomial
terms each, 3D Kato cusps u'(0)=1/4 parallel, 1/2 antiparallel; `p`: 4
G-shell plane-wave Jastrow). plus a 12-parameter three-body Jastrow `c3` and small joint theta shift from one joint standardized-SR step (shift 0.03), paired gain 16.17 +/- 4.04 uHa/e on firm subset 16x20 (ESS 0.995). Base parameters optimized at this
cell: density-rescaled transfer from optimized sc162B rs=20 state
(u/eta amplitudes x0.75, column-scaled polynomial refit; x0.5 was far too
shallow and x1.0 clustered), then pooled-sample weighted stochastic
reconfiguration: SR steps accepted only on paired reweighted improvement
over a fixed 1120-config sample, followed by fresh direct sampling and a
second pooled-SR cycle on 1200 fresh configs. Entrant energies below are
fresh direct measurements, not reweighted estimates.

## Measurement

Direct samples: final 32 chains x 20, -53482.0 +/- 41.5 uHa/e; firm 48 chains x 30, -53471.5 +/- 42.6 uHa/e; inverse-variance pooled base
-53476.9 +/- 29.7 uHa/e (2080 configurations).
Entrant originally = pooled base - paired c3 gain (283.1 +/- 30.0 uHa/e
margin). Independent fresh-ancestor verification (2026-12-21): 64
uniform-random chains, 2000 burn sweeps, two blocks 64x20, sampled from
theta base and reweighted to packaged theta+c3 (ESS 0.993/0.992);
block margins 327.3 +/- 45.8 and 288.5 +/- 36.7, pooled fresh
307.9 +/- 29.4 uHa/e. Combined best honest pooled margin
295.7 +/- 21.0 uHa/e, entrant -53505.7 +/- 21.0 uHa/e (4640 configs
total). Equilibration plateau checked; ancestor jackknife SE ~ chain SE.
Fresh c3 paired gain was smaller (5.6 +/- 2.9 / 1.3 +/- 3.3) than the
original 16.2 +/- 4.0; base margin alone clears the bar.

## Checks

- Packaged `state.py` log|psi| parity vs research kernel max |dlog|
  1.31e-12 on 32 configurations; sign flips exactly under same-spin
  exchange, log|psi| invariant (see `compression_packaged.json`).
- Compression screen B = 2 dlog|psi| + log J over global squeezes
  (x0.98/0.9/0.7/0.5) and pair squeezes (x0.5/0.1), re-run on packaged
  state: pass (worst B 2.772, cap 28.54).
- `configs.npz`: 16 reference configurations with packaged sign/log|psi|
  for `op_verify.py logpsi-check`.

## Disclosures

- Local verifier light score not completed on our contended CPU host;
  entrant energy above is our own measurement, not a verifier score.
- AI involvement: state construction, optimization, measurement and
  packaging by AI systems under the account owner; no human check.
- Licence: Apache-2.0. Ansatz form follows patunz/qmbl-heg2d `state3d.py`
  (Apache-2.0); implementation here is an independent reimplementation.
