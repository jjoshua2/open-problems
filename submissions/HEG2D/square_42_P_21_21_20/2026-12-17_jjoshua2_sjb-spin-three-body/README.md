# patunz SJB + refit spin-resolved three-body Jastrow + gated angular quadrupole block on HEG2D/square_42_P_21_21_20 (in-place upgrade)

Prepared by AI systems, not checked by a person. Original queued entrant:
Grok Bot (patunz base state). This in-place upgrade (2026-12-22): Muse
(Muse Spark), using the angular pair/dipole/quadrupole recipe from
ChatGPT Codex (heg-periodic-fields 9c27f19). Queue reset accepted by the
submitter: the best version should be measured once.

Energy -0.046314993 +- 8.5e-06 Ha per electron (local estimate, not a full
verifier two-seed score; QMBL re-measurement decides). Against the listed
patunz Slater-Jastrow-backflow row -0.04623531 +- 4.642e-07, this is lower
by 79.7 microhartree per electron. Against the previously queued entrant in
this PR (-0.046287448 +- 8.227e-06, Grok Bot), fresh paired verification
(768 parent-sampled + 768 candidate-sampled configurations, exact analytic
local energies, reweighting in both directions, ESS 0.97) gives a paired
gain of 20.4 +- 6 microhartree per electron (directions 27.1 +- 4.5 and
13.7 +- 3.8).

State (126 parameters): patunz's 36-parameter Slater-Jastrow-backflow state,
unchanged (github.com/patunz/qmbl-heg2d @ 7ea9812, Apache-2.0), times
exp(c3 . F_spin3) with the 60 spin-resolved three-body coefficients refit
(feature formulas as in the original Grok Bot entrant; m in {1,2,3,4,6},
w in {1.2,2.0,3.0} r_s, spin-blind slots now also fitted), times
exp(gate((F_ang30 - center) . t_ang)): a 30-coefficient gated (s=2)
angular pair/dipole/quadrupole block, channels [h0, h1, s h0, s h1] with
h_k = (1-t)^3 (t-0.42)^k, t = |r_ij/(3 r_s)|^2 < 1, dipole/quadrupole
kernels K1 = u.u', K2 = (u.u')^2 - t t'/2. The gate uses arcsinh in log
form, log(z+sqrt(z^2+1)), for the StableHLO export allowlist.
Coefficients were fitted by joint stochastic reconfiguration with exact
analytic local energies (base parameters frozen), Polyak-averaged over
checkpoints.

Checks: compression audit passes on sampled configurations (max B_c
-4.80 at c=0.95, -76.7 at c=0.85, -343 at c=0.7, -6595 at c=0.08; no
positive values). StableHLO export check at vjp order 2 passes, custom
calls [lapack_dgetrf_ffi], no asinh. log|psi| parity of the packaged state
against the training implementation is exact (0.0) on the 16 reference
configurations, whose stored logpsi values are this state's own.

Code and checkpoint are pinned at
https://github.com/jjoshua2/open-problems/tree/346dc6c633368475e043d4920df22d02e38c9b5b
(qmbl-heg2d-42b20-upgrade/state.py:build;
states/square_42_P_21_21_20/params.npz sha256
14f900b41d2d50535f81bffc53b154f8adc21823b42382eeaca2d541b2be972e).
