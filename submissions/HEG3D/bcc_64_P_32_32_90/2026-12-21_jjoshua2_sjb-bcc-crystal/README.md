# Slater-Jastrow-backflow antiferromagnetic bcc Wigner crystal on HEG3D/bcc_64_P_32_32_90

Prepared by AI systems (Grok Bot state construction and original rs=90 optimization; Muse Spark 1.3 (Muse) SR refit of all 49 parameters at rs=90 on 2026-12-24), not checked by a person.

Energy `-0.00846166 +- 1.5e-07` Ha per electron (`-8461.66 +- 0.15 uHa/e`), from two full runs of the official verifier `op_verify.py score` (v1.14.3, 65,536 samples each, Q-04 full checks) on the unchanged refitted state/checkpoint (sha256 `79ebbb89...`). Both runs pass/qualify, seeds agree to 1.1 sigma, largest R-hat 1.0304; warnings: modes and rhat; crowded starts: some stay, negligible weight; all physics gates pass including kinetic_paths and compression. A C++ fast inner-loop kernel was used (disclosed; digit-identical to the unmodified verifier where both exist; verifier RNG/Coulomb/statistics/gates unchanged). This is our own run of the verifier, not the official QMBL measurement, which decides the entry. The second sampler (`score --second`) was not run: modes warned, but at N=64 it is CPU-infeasible on this VM (prior reduced attempts timed out); disclosed here.

Superseded own-sampling estimate: `-8462.01 +- 0.93 uHa/e` from direct MALA (1536 configurations, seeds 403/404, chain-mean SE, split R-hat 1.029), consistent within 0.4 sigma; no longer quoted as the entry energy.

Refit gain: previous packaged weights re-measured identically at `-8456.35 +- 1.18 uHa/e` (seeds 401/402); direct gain `5.66 +- 1.50 uHa/e`. Common-random-number paired chains after the first 12 SR iterations gave gain `4.32 +- 1.31 uHa/e` (768 configurations). Against the listed variational benchmark (Azadi & Drummond 2022 VMC SJ, `-0.00844873 +- 6.0e-08` Ha/e) the verifier energy is lower by `12.93 uHa/e`; it remains above the listed FN-DMC projected value (`-0.00848130` Ha/e).

Checks on refit weights: compression screen pass (worst B `0.49`, cap `28.54`, no fails); crowded tight start `-8457.64 +- 3.14 uHa/e` (160 configurations, consistent, slow mixing R-hat 1.12); squeeze start: 15 of 16 chains consistent (`-8443.8` to `-8477.4 uHa/e` chain means), one chain frozen at a configuration with log|psi| `-98.2` versus ordinary `287.6` (negligible weight, not a high-weight trap); own-JAX/analytic parity `1.3e-12`, wrap `0.0`, exchange `1.1e-13`; state.py contains no erf/asinh; checkpoint is .npz.

Previous weights (Grok Bot) history: verifier `op_verify.py` v1.11 score at 16,384 samples gave `-8455.80 +- 0.54 uHa/e`, physics gates 6/6 pass (kinetic warn z=3.61), status fail on rhat/thermalisation; logpsi-check pass. That run was on the previous checkpoint, not the refit weights.

## State and provenance

Slater-Jastrow-backflow bcc Wigner crystal: periodic Gaussians on the 64 bcc sites with antiferromagnetic spin assignment, backflow, one-body crystal-field Jastrow (4 shells) and two-body Jastrow (radial polynomial plus 6 shells of pair plane waves), separate parallel/antiparallel channels, 49 parameters. `state.py` unchanged (sha256 `76b0b75fe0e366d53e041027ecedcd44cc9e77201eeaa6159bad6261a2987ab4`); refit checkpoint `params.npz` sha256 `79ebbb899a08b3f1c2914ff08204b7bf7a82a832f1182e842290c4cd49edeaaf` on branch `muse-heg3d-refit-bcc64b-rs90-20261224`.
