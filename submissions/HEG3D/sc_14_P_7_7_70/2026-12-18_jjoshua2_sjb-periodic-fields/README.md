# Slater-Jastrow-backflow + 93-parameter unified spin-and-charge periodic field (Grok Bot & Codex/ChatGPT, base state by patunz) on HEG3D/sc_14_P_7_7_70

Prepared by an AI system (Grok Bot), not checked by a person.

Energy -0.010731326 +- 3.016e-6 Ha per electron, from one run of the verifier (op_verify.py v1.11; local-energy chunk 8 through a resumable wrapper that only splits evaluation and checkpoints completed sample blocks) with a budget of 4096 samples (seed 171217, status fail, qualified false).
This is our own short estimate, not a full two-seed score.
Physics gates: madelung pass; kinetic_estimators pass; continuity pass; repeat pass; antisymmetry pass; twist pass.
The kinetic-estimator gate passes, but its two kinetic estimates differ by -5.46e-4 +- 3.10e-4 Ha total (-39.0 +- 22.1 uHa/e, about 1.8 sigma), a mild discrepancy that is disclosed here.

This is a short 4096-sample light estimate from one run of the verifier; QMBL re-measures the state on receipt (two independent measurements on its GPU), and that re-measurement decides the entry.

Convergence: the run's status is "fail" on the R-hat gate only (max split R-hat 1.2556 at 4096 samples; e_loc R-hat 1.0634, log|psi| R-hat 1.2556); ESS bulk 1350, tail 3767, IAT 3.03; high-log|psi| chains 0.148.
All 6 physics gates pass. No longer JAX R-hat rerun was done on CPU (independent long CPU walks reported in research/heg-periodic-fields/unified/README.md).

Against the best variational value now listed for this instance, patunz's Slater-Jastrow-backflow entry -0.01053783 +- 5.443e-7 Ha per electron, this official estimate is lower by about 193.50 microhartree per electron (63.15 combined sigma). It is also about -18.70 microhartree per electron below the previous revision of this PR (-0.010712621 Ha/e).

## State and credits

- **Base state:** patunz's 36-parameter 3D Slater-Jastrow-backflow state for HEG3D/sc_14_P_7_7_70 (https://github.com/patunz/qmbl-heg2d, commit 7ea9812f993ef36a26f9329a588ad6525f91a86e, Apache-2.0), unchanged.
- **Unified spin-and-charge periodic field (57 parameters; 93 total):** Designed and fitted by Codex/ChatGPT in https://github.com/jjoshua2/open-problems branch heg-periodic-fields, commit 2b35a02f60e3c9f1086bf819e5302105bf46fd71 (https://github.com/jjoshua2/open-problems/blob/2b35a02f60e3c9f1086bf819e5302105bf46fd71/research/heg-periodic-fields/unified/README.md, state.py, params-rs70.npz, Apache-2.0), and verified in JAX by Grok Bot. It replaces the earlier multi-layer periodic-field + neutral-Gaussian spectrum stack with a single bounded layer cap(t) = t / (1 + (t/6)^6)^(1/6) over:
  1. 32 local C^inf sixth-order torus-periodic features across 4 widths (0.48, 0.68, 0.95, 1.35 in r_s units): 2 spin-resolved pair channels, 3 distinct-neighbor vector contractions, and 3 traceless rank-2 tensor contractions per width.
  2. 12 charge reciprocal-shell powers (|rho_up + rho_dn|^2 - N) and 12 spin reciprocal-shell powers (|rho_up - rho_dn|^2 - N) over shells with squared integer norm up to 13, plus 1 offset.
  All correction factors are strictly positive (preserving the base nodal surface) and C^inf torus-periodic.
- **Independent parity, symmetries & logpsi-check:** Pure-NumPy evaluation matches JAX to max_amp_err = 7.816e-14, max_phase_err = 0.000e+0 (periodicity 1.07e-14, translation 1.78e-14, antisymmetry 3.55e-15, O_h 3.20e-14); op_verify.py logpsi-check passes with max_abs_dlog_abs = 0.0, max_abs_dphase = 0.0.
- **3D compression & trapping audit (caudit3d.py) & uniform-compression caveat:** Starting from equilibrated 3D MCMC configurations (8 chains, 600-step burn-in, c-scan down to c = 0.08, 2400-step trap test from c = 0.14): max B = -15.75 (strictly negative), 0/8 trapped chains, finite = true, continuity at 1e-4 bohr = 8.43e-4, spread E_loc/e = -0.010680 vs compressed-start E_loc/e = -0.010765. Note: the separate uniform-random 0.85 compression stress test fails on this state (as documented in unified/SPIN.md: "Separate 0.85 uniform stress has already failed for all six").
