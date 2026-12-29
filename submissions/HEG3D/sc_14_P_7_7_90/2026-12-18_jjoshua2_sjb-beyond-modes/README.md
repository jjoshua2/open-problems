# Slater-Jastrow-backflow + modes backflow + higher-shell collective backflow + 28-orbit charge bispectrum (Grok Bot & ChatGPT Codex, base state by patunz) on HEG3D/sc_14_P_7_7_90

Prepared by an AI system (Grok Bot), not checked by a person.

Energy **-0.008521916 +- 2.66e-07 Ha per electron** (-8521.92 +- 0.27 µHa per electron), from two full runs of the verifier `op_verify.py score` (v1.14.2, 65,536 samples each) with seeds drawn at random before the runs. The two agree to 0.40 sigma, and `combine` returns `verified: true` with no problems. This is our own run of the verifier, not the official measurement. The state and weights are unchanged.

| Seed | Energy (µHa per electron) | Largest R-hat | Status |
|---|---|---|---|
| 2193202363 | -8521.81 +- 0.37 | 1.0228 | warn, qualified |
| 3326466966 | -8522.03 +- 0.38 | 1.0197 | warn, qualified |

- **Gates:** no gate failed in either run. The only warning is `rhat` (above 1.01, below the 1.05 limit).
- **Physics gates (both runs):** madelung pass; kinetic_paths pass; kinetic_estimators pass; continuity pass; gradient pass; compression pass; repeat pass; antisymmetry pass; twist pass.
- **Against the best variational value now listed**, patunz's Slater-Jastrow-backflow entry -0.00824671 +- 4.295e-07 Ha per electron, this is lower by 275.2 +- 0.5 µHa per electron.
- **Against the previous stated energy of this entry:** the short 4096-sample run quoted before (-0.008521374 +- 1.477e-06 Ha per electron, status fail on R-hat) agrees with the full runs within 1 sigma.
- **Not done:** the verifier's second sampler (`score --second`). The energy is below a listed extrapolated value (CCD), so `claim_ready` is false. This does not affect `verified`.
- Seeds and raw scorecards: https://github.com/jjoshua2/open-problems/pull/11

This submission upgrades PR #65. Compared with the previous entry in this PR (-0.008503965 +- 2.316e-06 Ha per electron, same seed and budget), this estimate is lower by 17.41 microhartree per electron (6.34 combined sigma).

Earlier short run (4096 samples, seed 171217): its status was "fail" on the R-hat gate only (max split R-hat 1.2954 at 4096 samples;
e_loc R-hat 1.0339, log|psi| R-hat 1.2954); ESS bulk 2642, tail 3568, IAT 1.56; high-log|psi| chains 0.180.
Convergence gates: chains pass; rhat fail; ess warn; sigma_agreement pass; thermalisation pass; tails pass; acceptance pass; modes warn. All 6 physics gates pass. The error bar may be underestimated because of the failed R-hat gate. The two full runs above replace this short run.

Against the best variational value now listed for this instance, patunz's Slater-Jastrow-backflow entry -0.00824671 +- 4.295e-07 Ha per
electron, that earlier short estimate was lower by about 274.66 microhartree per electron (178.52 combined sigma).

## State and credits

- **Base state:** patunz's 36-parameter 3D Slater-Jastrow-backflow state (github.com/patunz/qmbl-heg2d, commit 7ea9812f993ef36a26f9329a588ad6525f91a86e, Apache-2.0).
- **Modes state (116 parameters = base 36 + node 23 + field 57):** the spin, charge and momentum-dependent backflow state by ChatGPT Codex in jjoshua2/open-problems branch heg-periodic-fields commit 1ec3a082e4ba531b532d5855c2d15626b053a395 (https://github.com/jjoshua2/open-problems/blob/1ec3a082e4ba531b532d5855c2d15626b053a395/research/heg-periodic-fields/modes/README.md, Apache-2.0).
- **Additions by Grok Bot (150 parameters total):** `node_ext` (6), multi-shell k-space collective spin/charge backflow for n^2 in {2, 3, 5}; `bisp` (28), a C^inf periodic 3-body charge bispectrum Re[rho_c(G1) rho_c(G2) rho_c(-G1-G2)] over the 28 cubic orbits with n^2 <= 8, added inside the existing C_6 limiter. The evaluator reduces exactly to the modes evaluator when the extra parameters are zero. All added features are periodic and invariant under translation, inversion, the cubic group, spin flip and particle exchange.
- **Independent check vs modes:** fresh paired direct evaluation on 8 blocks (4096 samples) gave a paired saving of 0.92 +- 0.16 uHa/e over the modes state (5.79 sigma).
- It replaces the 93-parameter unified spin-and-charge periodic-field state previously in this PR.
- **Independent parity & logpsi-check:** Independent NumPy evaluation matches JAX to max_amp_err = 1.776e-13, max_phase_err = 0.000e+00; torus shift max amp err = 1.847e-13; op_verify.py logpsi-check passes with max_abs_dlog_abs = 0.0, max_abs_dphase = 0.0.
- **3D compression & trapping audit (caudit3d.py):** scan max B = -11.26 (strictly negative), 0/8 trapped chains, finite = True, continuity at 1e-4 bohr = 1.54e-03, spread E_loc/e = -0.008546 vs compressed-start E_loc/e = -0.008505.
- Checkpoint sha256 953e13ae8dea5555c91ca6eead9dd04704e5f0889189e273e9d1ace8cc20ba27.
