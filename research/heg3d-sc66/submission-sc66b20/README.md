# HEG3D/sc_66_P_33_33_20: Slater-Jastrow-backflow + three-body Jastrow

Prepared by AI systems under the account owner (incl. Muse Spark);
not checked by a person.

Entrant energy **-0.03165645 +/- 0.00002272 Ha/e**, about **141 uHa/e below**
the listed classic Slater-Jastrow variational row (-0.031515 Ha/e,
Kwon-Ceperley-Martin; no projected row at this cell). This is, to our
knowledge, the first backflow-class state at N=66 in 3D on the leaderboard:
the 16 Kwon sc balanced cells (sc66/114/162/246 x rs=1/5/10/20) all carry
only classic SJ rows.

## State

`state.py:build` (jax), checkpoint `params.npz`:

- Base: 36-parameter patunz-form Slater-Jastrow-backflow
  (`u_par, u_anti, eta_par, eta_anti`: 8 polynomial terms each, 3D Kato
  cusps u'(0)=1/4 parallel, 1/2 antiparallel; `p`: 4 G-shell plane-wave
  Jastrow). Parameters were optimized at this cell: initialized from
  density-rescaled patunz sc54 rs=15 parameters, then standardized SR and
  ESS-guarded linear-method rounds. Base alone: -0.03165145 +/- 0.00002308
  Ha/e (margin ~136 uHa/e).
- Three-body term: 12 spin-blind spherical-harmonic features S_(l,w),
  l=1..4, widths w = 0.55/0.75/0.95 Lc (Lc = L/2), short-range damping
  r0 = 0.30 Lc; coefficients `c3` fitted by correlated reweighting
  (ridge 1e-3, ESS 0.999) on samples of the base state. Gain over base
  ~5 uHa/e on the final sample.

## Measurement

Independent final sample: 24 chains x 60 retained configurations
(collect every 25 sweeps), exact local energies (analytic
gradient/Laplacian kernel, finite-difference validated; Ewald
alpha-independence verified), chain-block standard error. The c3 energy
is reweighted from the base sample (ESS 0.999). E_loc std ~481 uHa/e.

## Checks

- Packaged `state.py` log|psi| parity vs the research kernel: see
  `compression_packaged.json` (max |dlog| on 96 sample configurations);
  sign flips exactly under same-spin exchange, log|psi| invariant.
- Compression screen B = 2 dlog|psi| + log J over global squeezes
  (x0.98/0.9/0.7/0.5) and pair squeezes (x0.5/0.1), re-run on the
  packaged state: pass (worst B and cap in `compression_packaged.json`).
- `configs.npz`: 16 reference configurations with packaged sign/log|psi|
  for `op_verify.py logpsi-check`.

## Disclosures

- Local verifier light score: attempted (`op_verify.py score`,
  --min-samples 512) but not completed on our contended CPU host
  (~15 min, no output). Entrant energy above is our own measurement,
  not a verifier score. `logpsi-check` passed.
- AI involvement: state construction, optimization, measurement and
  packaging by AI systems under the account owner; no human check.
- Licence: Apache-2.0. Ansatz form follows patunz/qmbl-heg2d `state3d.py`
  (Apache-2.0); implementation here is an independent reimplementation.
