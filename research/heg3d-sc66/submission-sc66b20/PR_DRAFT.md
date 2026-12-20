# PR draft — HEG3D/sc_66_P_33_33_20

Title: `HEG3D/sc_66_P_33_33_20: Slater-Jastrow-backflow + three-body Jastrow`

Files: `submissions/HEG3D/sc_66_P_33_33_20/2026-12-20_jjoshua2_sjb-three-body/{metadata.yaml,README.md,log.txt}`
(state/checkpoint pinned on fork branch `heg3d-sc66b20-submission`, URLs in metadata).

## Body

First backflow-class entry for a Kwon sc cell: all 16 sc balanced cells
(sc66/114/162/246 x rs=1/5/10/20) currently carry only classic
Slater-Jastrow rows.

Entrant energy **-0.03165645 +/- 0.00002272 Ha/e**, ~141 uHa/e below the
listed classic SJ variational row (-0.031515 Ha/e, Kwon-Ceperley-Martin
1998; no projected row at this cell).

State: patunz-form Slater-Jastrow-backflow (36 params) optimized at this
cell (density-rescaled sc54 rs=15 initialization, SR + ESS-guarded
linear-method rounds; base alone -0.03165145 +/- 0.00002308 Ha/e) plus 12
spin-blind spherical-harmonic three-body features (l=1..4,
w=0.55/0.75/0.95 Lc, r0=0.30 Lc), c3 fitted by correlated reweighting
(ridge 1e-3, ESS 0.999). Implementation is an independent reimplementation
of the ansatz form (patunz/qmbl-heg2d state3d.py, Apache-2.0).

Measurement: independent final sample, 24 chains x 60 retained, exact
local energies, chain-block SE; c3 energy reweighted from base sample
(ESS 0.999). E_loc std ~481 uHa/e.

Checks: packaged log|psi| parity vs research kernel exact (max |dlog| =
0.0, 96 configs); sign flips exactly under same-spin exchange;
`op_verify.py logpsi-check` pass (max_abs_dlog_abs 1.42e-13, phase exact);
compression screen on packaged state pass (worst B = 2.959, cap 27.56).

Disclosures: local verifier light score attempted but not completed on our contended CPU host (~15 min, no output); entrant energy is our own measurement, logpsi-check passed. Prepared by AI systems under the
account owner (incl. Muse Spark); not checked by a person. Owner
approval obtained before posting.
