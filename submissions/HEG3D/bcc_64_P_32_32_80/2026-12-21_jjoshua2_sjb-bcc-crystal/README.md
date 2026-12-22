# Slater-Jastrow-backflow antiferromagnetic bcc Wigner crystal on HEG3D/bcc_64_P_32_32_80

Prepared by an AI system (Grok Bot), not checked by a person.

Energy `-0.00941656 +- 6.51e-07` Ha per electron (`-9416.56 +- 0.65 uHa/e`), from one run of the verifier (`op_verify.py` v1.11; local-energy chunked at `QV_CHUNK=2` through a wrapper that only splits evaluation and checkpoints completed chunks) with a longer sample budget of 16,384 samples (`--min-samples 16384`, `seed 171217`, `status fail`, `stop budget`). The burn-in stays the verifier's fixed 2,000 moves. This is our own single-seed estimate, not a full two-seed score; QMBL re-measures the state on receipt (two independent measurements on its GPU), and that re-measurement decides the entry.

Physics gates (6/6 pass): `madelung` pass (`8.67e-19`); `kinetic_estimators` **warn** (`z = 4.00`, `T_lap = 0.05469016` vs `T_grad = 0.05600631`, diff `-1.32e-03 +- 3.29e-04`; warning band `3 <= z < 5`, fail at `z >= 5`); `continuity` pass (`2.30e-11`, tol `1e-06`); `repeat` pass (`6.20e-16`, tol `1e-08`); `antisymmetry` pass (`1.14e-13`, 70 pairs); `twist` pass (`5.68e-14`).

Kinetic-gate history (longer budget): the first 4,096-sample block, taken right after the fixed 2,000-move burn-in, has `kinetic_estimators` `z = 8.61` (fail). Later blocks are equilibrated: block 1 `z = 0.43`, block 2 `z = 0.33`, block 3 `z = 1.13`. Cumulative `z` fell to `5.64` at 8,192 samples and `5.21` at 12,288 (both fail), and to `4.00` (warn, pass) at 16,384. Block mean energies are stable (`-0.00941562`, `-0.00941534`, `-0.00941700`, `-0.00941829` Ha/e), so the early drift shows up in the kinetic balance rather than as a large energy shift.

Convergence disclosure: `status` is `fail` (`qualified: false`) due to `rhat` -- `e_loc` split R-hat bulk `1.0277` (folded `1.0071`), `log|psi|` split R-hat bulk `1.1542` (folded `1.0492`), above `1.05`. Other convergence gates: `chains` pass (`M = 128`); `ess` warn (`ESS bulk 3618, tail 6524, IAT 4.53`); `sigma_agreement` pass (`max/min = 1.06`); `thermalisation` pass (`Geweke z +1.91, halves z +1.73, MSER cut 4.0%`); `tails` pass (`Hill alpha = 7.03`); `acceptance` pass (`frozen chains = 0`); `modes` warn (`high-log|psi| chains 0.320 at +2.08, weight 20.6`).

Against the listed variational benchmark (Azadi & Drummond 2022 VMC SJ, antiferromagnetic bcc crystal, `-0.00939930 +- 3.0e-07` Ha/e), this estimate is lower by `17.26 uHa/e` (`24.1 sigma` on the verifier's combined comparison). It remains above the listed FN-DMC projected value (`-0.00944840` Ha/e), as a variational estimate should.

## State and provenance

The wavefunction is a Slater-Jastrow-backflow state for the bcc Wigner crystal: periodic Gaussians centred on the 64 bcc lattice sites with an antiferromagnetic spin assignment, backflow, a one-body crystal-field Jastrow (4 shells) and a two-body Jastrow (radial polynomial plus 6 shells of pair plane waves), with separate parallel- and antiparallel-spin channels (49 parameters). Radial functions use a `C^2` cutoff at the inscribed-sphere radius of the bcc Wigner-Seitz cell, so the state is strictly periodic. Parameters were optimized by stochastic reconfiguration.

## Pre-scoring checks

- `op_verify.py logpsi-check` on 16 test configurations: **PASS** (`max_abs_dlog_abs = 0.0`, `max_abs_dphase = 0.0`).
- The verifier's own physics gates (`continuity`, `repeat`, `antisymmetry`, `twist`, `madelung`) all pass on the scored samples, as listed above.

Code: https://github.com/jjoshua2/open-problems/tree/qmbl-heg3d-bcc64-32-32-80-code/qmbl-heg3d-bcc64-32-32-80 (`state.py` sha256 `76b0b75fe0e366d53e041027ecedcd44cc9e77201eeaa6159bad6261a2987ab4`); checkpoint `params.npz` sha256 `b5f211fa84a6f89cf303a4cc1ea4bb75a3fe7d3455827b42a852e45865d3dd6f`.
