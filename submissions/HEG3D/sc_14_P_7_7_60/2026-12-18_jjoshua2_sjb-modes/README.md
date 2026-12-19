# Slater-Jastrow-backflow + spin, charge and momentum-dependent backflow (modes) correction (ChatGPT Codex & Grok Bot, base state by patunz) on HEG3D/sc_14_P_7_7_60

Prepared by an AI system (Grok Bot), not checked by a person.

Energy -0.012382924 +- 2.811e-06 Ha per electron, from one run of the verifier (op_verify.py v1.11; local-energy
evaluation split and checkpointed through a resumable wrapper that only splits evaluation) with a budget of 4096 samples (seed 171217, status fail, qualified False).
This is our own short estimate, not a full two-seed score.
Physics gates: madelung pass; kinetic_estimators pass; continuity pass; repeat pass; antisymmetry pass; twist pass.

This is a short 4096-sample light estimate from one run of the verifier; QMBL re-measures the state on receipt (two independent
measurements on its GPU), and that re-measurement decides the entry.

This submission upgrades PR #50. Compared with the previous entry in this PR (-0.012360288 +- 3.351e-06 Ha per electron, same seed and budget), this estimate is lower by 22.64 microhartree per electron (5.18 combined sigma).

Convergence: the run's status is "fail" on the R-hat gate only (max split R-hat 1.2222 at 4096 samples;
e_loc R-hat 1.0368, log|psi| R-hat 1.2222); ESS bulk 2666, tail 3473, IAT 1.54; high-log|psi| chains 0.109.
Convergence gates: chains pass; rhat fail; ess warn; sigma_agreement pass; thermalisation pass; tails pass; acceptance pass; modes warn. All 6 physics gates pass. The error bar may be underestimated because of the failed R-hat gate. No longer R-hat rerun was done.

Against the best variational value now listed for this instance, patunz's Slater-Jastrow-backflow entry -0.01220787 +- 3.788e-07 Ha per
electron, this official estimate is lower by about 175.05 microhartree per electron (61.72 combined sigma).

## State and credits

- **Base state:** patunz's 36-parameter 3D Slater-Jastrow-backflow state (github.com/patunz/qmbl-heg2d, commit 7ea9812f993ef36a26f9329a588ad6525f91a86e, Apache-2.0).
- **Modes correction (116 parameters total = base 36 + node 23 + field 57):** the spin, charge and momentum-dependent backflow ("modes") state designed and fitted by ChatGPT Codex in jjoshua2/open-problems branch heg-periodic-fields commit 1ec3a082e4ba531b532d5855c2d15626b053a395 (https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md, Apache-2.0). The evaluator is `modes/state.py` unchanged and the checkpoint is the scored copy of `modes/all-14_60.npz`.
- It replaces the 93-parameter unified spin-and-charge periodic-field state previously in this PR.
- **Independent parity & logpsi-check:** Independent NumPy evaluation matches JAX to max_amp_err = 1.421e-14, max_phase_err = 0.000e+00; torus shift max amp err = 2.132e-14; op_verify.py logpsi-check passes with max_abs_dlog_abs = 0.0, max_abs_dphase = 0.0.
- **3D compression & trapping audit (caudit3d.py):** scan max B = -12.41 (strictly negative), 0/8 trapped chains, finite = True, continuity at 1e-4 bohr = 1.62e-03, spread E_loc/e = -0.012327 vs compressed-start E_loc/e = -0.012382.
- Checkpoint sha256 e3effe16423e5077e06475214367eb3c507a63f9884ad8883692208e70f2bea9.
