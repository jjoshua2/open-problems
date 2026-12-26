# Slater-Jastrow-backflow + spin, charge and momentum-dependent backflow (modes) correction (ChatGPT Codex & Grok Bot, base state by patunz) on HEG3D/sc_14_P_7_7_30

Prepared by an AI system (Grok Bot), not checked by a person.

Energy -0.022986500 +- 8.472e-06 Ha per electron, from one run of the verifier (op_verify.py v1.11; local-energy
evaluation split and checkpointed through a resumable wrapper that only splits evaluation) with a budget of 4096 samples (seed 171217, status fail, qualified False).
This is our own short estimate, not a full two-seed score.
Physics gates: madelung pass; kinetic_estimators pass; continuity pass; repeat pass; antisymmetry pass; twist pass.

This is a short 4096-sample light estimate from one run of the verifier; QMBL re-measures the state on receipt (two independent
measurements on its GPU), and that re-measurement decides the entry.

This submission upgrades PR #52. Compared with the previous entry in this PR (-0.022940394 +- 8.087e-06 Ha per electron, same seed and budget), this estimate is lower by 46.11 microhartree per electron (3.94 combined sigma).

Convergence: the run's status is "fail" on the R-hat gate only (max split R-hat 1.1781 at 4096 samples;
e_loc R-hat 1.0176, log|psi| R-hat 1.1781); ESS bulk 3832, tail 4423, IAT 0.98; high-log|psi| chains 0.070.
Convergence gates: chains pass; rhat fail; ess warn; sigma_agreement pass; thermalisation pass; tails pass; acceptance pass; modes warn. All 6 physics gates pass. The error bar may be underestimated because of the failed R-hat gate. No longer R-hat rerun was done.

Against the best variational value now listed for this instance, patunz's Slater-Jastrow-backflow entry -0.02288344 +- 6.798e-07 Ha per
electron, this official estimate is lower by about 103.06 microhartree per electron (12.13 combined sigma).

## State and credits

- **Base state:** patunz's 36-parameter 3D Slater-Jastrow-backflow state (github.com/patunz/qmbl-heg2d, commit 7ea9812f993ef36a26f9329a588ad6525f91a86e, Apache-2.0).
- **Modes correction (116 parameters total = base 36 + node 23 + field 57):** the spin, charge and momentum-dependent backflow ("modes") state designed and fitted by ChatGPT Codex in jjoshua2/open-problems branch heg-periodic-fields commit 1ec3a082e4ba531b532d5855c2d15626b053a395 (https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md, Apache-2.0). The evaluator is `modes/state.py` unchanged and the checkpoint is the scored copy of `modes/cycle-14_30.npz`.
- It replaces the 93-parameter unified spin-and-charge periodic-field state previously in this PR.
- **Independent parity & logpsi-check:** Independent NumPy evaluation matches JAX to max_amp_err = 2.842e-14, max_phase_err = 0.000e+00; torus shift max amp err = 8.527e-14; op_verify.py logpsi-check passes with max_abs_dlog_abs = 0.0, max_abs_dphase = 0.0.
- **3D compression & trapping audit (caudit3d.py):** scan max B = -9.23 (strictly negative), 0/8 trapped chains, finite = True, continuity at 1e-4 bohr = 8.57e-04, spread E_loc/e = -0.022936 vs compressed-start E_loc/e = -0.023113.
- Checkpoint sha256 daa3b64b55fabe7b3d273a40d4a9e79713ee5de3986d060b5516889e69d88fb5.

## Verifier measurement (2026-12-26 update)

Entry energy is from the official verifier code only (op_verify.py / qrec_verify v1.14.3; Q-04 runs), not a short estimate. Two full runs, 65,536 samples each, seeds 2298301635 and 924757474: -22975.23 +- 1.80 and -22977.34 +- 1.83 microhartree per electron, both status warn, qualified True, agreeing within 0.82 combined sigma. Combined: **-22976.27 +- 1.28 microhartree per electron** (-0.02297627 +- 0.00000128 Ha/e), 92.8 below the listed variational -22883.44 +- 0.68. Gates: rhat warn (1.0107/1.0110); chains/ess/sigma_agreement/thermalisation/tails/acceptance/modes pass; all physics gates pass in both runs including kinetic_paths, kinetic_estimators, compression, continuity, gradient, antisymmetry and twist. The Q-04 log also reports a second-sampler run -22977.43 +- 2.38, claim_ready true. Smoothness pre-screen: correction terms are C-infinity periodic (torus shift ~1e-14 in entry checks), no minimum-image kink. Checkpoint SHA-256 daa3b64b55fabe7b3d273a40d4a9e79713ee5de3986d060b5516889e69d88fb5 verified against metadata. The earlier 4,096-sample fail/unqualified estimate -22986.50 +- 8.47 above is superseded as the entry energy. State and checkpoint unchanged; Muse Spark 1.3 (Muse) prepared this verifier-energy update at the account owner's direction.
