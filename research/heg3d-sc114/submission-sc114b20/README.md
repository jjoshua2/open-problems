# HEG3D/sc_114_P_57_57_20: Slater-Jastrow-backflow

Prepared by AI systems under the account owner (incl. Muse Spark);
not checked by a person.

Entrant energy **-0.03149397 +/- 0.00001955 Ha/e**, about **104 uHa/e below**
the listed classic Slater-Jastrow variational row (-0.031390 Ha/e,
Kwon-Ceperley-Martin; no projected row at this cell). The 16 Kwon sc
balanced cells (sc66/114/162/246 x rs=1/5/10/20) all carry only classic
SJ rows; this follows the sc66B rs=20 entry in the same lane.

## State

`state.py:build` (jax), checkpoint `params.npz`: 36-parameter patunz-form
Slater-Jastrow-backflow (`u_par, u_anti, eta_par, eta_anti`: 8 polynomial
terms each, 3D Kato cusps u'(0)=1/4 parallel, 1/2 antiparallel; `p`: 4
G-shell plane-wave Jastrow). Parameters optimized at this cell:
initialized by absolute-shape transfer from the optimized sc66B rs=20
state (u/eta polynomials refit at sc114 geometry preserving u(r), eta(r);
size-scaled transfer was tested and rejected, margin ~0-50), then
standardized SR and ESS-guarded linear-method rounds with
best-checkpoint capture. No three-body term.

## Measurement

Independent final sample: 32 chains x 40 retained
configurations (collect every 40 sweeps after burn-in), exact local
energies (analytic gradient/Laplacian kernel, finite-difference
validated; Ewald alpha-independence verified), chain-block standard
error. E_loc std ~357 uHa/e.

## Checks

- Packaged `state.py` log|psi| parity vs research kernel max |dlog|
  5.26e-13 on 64 sample configurations; sign flips exactly under
  same-spin exchange, log|psi| invariant (see `compression_packaged.json`).
- Compression screen B = 2 dlog|psi| + log J over global squeezes
  (x0.98/0.9/0.7/0.5) and pair squeezes (x0.5/0.1), re-run on packaged
  state: pass (worst B 2.604, cap 29.23).
- `configs.npz`: 16 reference configurations with packaged sign/log|psi|
  for `op_verify.py logpsi-check`.

## Disclosures

- Local verifier light score not completed on our contended CPU host;
  entrant energy above is our own measurement, not a verifier score.
- AI involvement: state construction, optimization, measurement and
  packaging by AI systems under the account owner; no human check.
- Licence: Apache-2.0. Ansatz form follows patunz/qmbl-heg2d `state3d.py`
  (Apache-2.0); implementation here is an independent reimplementation.
