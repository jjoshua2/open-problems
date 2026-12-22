# Slater-Jastrow-backflow antiferromagnetic bcc Wigner crystal on HEG3D/bcc_64_P_32_32_90

Prepared by an AI system (Grok Bot), not checked by a person.

Energy `-0.00845580 +- 5.42e-07` Ha per electron (`-8455.80 +- 0.54 uHa/e`), from one run of the verifier (`op_verify.py` v1.11; local-energy chunked at `QV_CHUNK=2` through a wrapper that only splits evaluation and checkpoints completed chunks) with a longer sample budget of 16,384 samples (`--min-samples 16384`, `seed 171217`, `status fail`, `stop budget`). The burn-in stays the verifier's fixed 2,000 moves. This is our own single-seed estimate, not a full two-seed score; QMBL re-measures the state on receipt (two independent measurements on its GPU), and that re-measurement decides the entry.

Physics gates (6/6 pass): `madelung` pass (`6.07e-18`); `kinetic_estimators` **warn** (`z = 3.61`, `T_lap = 0.04734964` vs `T_grad = 0.04872468`, diff `-1.38e-03 +- 3.81e-04`; warning band `3 <= z < 5`, fail at `z >= 5`); `continuity` pass (`2.45e-11`, tol `1e-06`); `repeat` pass (`3.03e-16`, tol `1e-08`); `antisymmetry` pass (`1.71e-13`, 70 pairs); `twist` pass (`5.68e-14`).

Kinetic-gate history (longer budget): the first 4,096-sample block, taken right after the fixed 2,000-move burn-in, has `kinetic_estimators` `z = 9.11` (fail). Later blocks are equilibrated: block 1 `z = 1.33`, block 2 `z = 0.05`, block 3 `z = 1.74`. Cumulative `z` fell to `6.19` at 8,192 samples and `5.18` at 12,288 (both fail), and to `3.61` (warn, pass) at 16,384. Block mean energies are stable after the first block (`-0.00845926`, `-0.00845366`, `-0.00845492`, `-0.00845538` Ha/e), so the early drift shows up mainly in the kinetic balance.

Convergence disclosure: `status` is `fail` (`qualified: false`) due to `rhat` and `thermalisation`. `e_loc` split R-hat bulk `1.0276` (folded `1.0049`); `log|psi|` split R-hat bulk `1.1526` (folded `1.0457`), above `1.05`. `thermalisation` fail: `Geweke z -2.90, halves z -1.25, MSER cut 24.0% (z -3.64)`. Other convergence gates: `chains` pass (`M = 128`); `ess` warn (`ESS bulk 3640, tail 8111, IAT 4.54`); `sigma_agreement` pass (`max/min = 1.06`); `tails` pass (`Hill alpha = 8.00`); `acceptance` pass (`frozen chains = 0`); `modes` warn (`high-log|psi| chains 0.352 at +2.16, weight 26.2`).

Against the listed variational benchmark (Azadi & Drummond 2022 VMC SJ, antiferromagnetic bcc crystal, `-0.00844873 +- 6.0e-08` Ha/e), this estimate is lower by `7.07 uHa/e` (`13.0 sigma` on the verifier's combined comparison). It remains above the listed FN-DMC projected value (`-0.00848130` Ha/e), as a variational estimate should.

## State and provenance

The wavefunction is a Slater-Jastrow-backflow state for the bcc Wigner crystal: periodic Gaussians centred on the 64 bcc lattice sites with an antiferromagnetic spin assignment, backflow, a one-body crystal-field Jastrow (4 shells) and a two-body Jastrow (radial polynomial plus 6 shells of pair plane waves), with separate parallel- and antiparallel-spin channels (49 parameters). Radial functions use a `C^2` cutoff at the inscribed-sphere radius of the bcc Wigner-Seitz cell, so the state is strictly periodic. Parameters were initialized from the `bcc_64_P_32_32_80` state and re-optimized at `r_s = 90` by stochastic reconfiguration. The state code is identical to that of PR #148 (`state.py` sha256 `76b0b75f...`).

## Pre-scoring checks

- `op_verify.py logpsi-check` on 16 test configurations: **PASS** (`max_abs_dlog_abs = 0.0`, `max_abs_dphase = 0.0`).
- Trap audit (uniform-random and compressed-0.25 starts, 8 chains each): 0 trapped chains in either start.
- The verifier's own physics gates (`continuity`, `repeat`, `antisymmetry`, `twist`, `madelung`) all pass on the scored samples, as listed above.

Code: https://github.com/jjoshua2/open-problems/tree/qmbl-heg3d-bcc64-32-32-90-code/qmbl-heg3d-bcc64-32-32-90 (`state.py` sha256 `76b0b75fe0e366d53e041027ecedcd44cc9e77201eeaa6159bad6261a2987ab4`); checkpoint `params.npz` sha256 `f4225d73a641baae581ebb6e59c94209f1ba6370013e335b9e692dbc01b8def6`.
