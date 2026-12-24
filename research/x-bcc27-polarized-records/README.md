# X-bcc27-polarized-records (HUB-120): polarized 3D bcc 27e

Checkpoint, 2026-12-24 ~07:12 ET. Claim: research-index claims/X-bcc27-polarized-records.md (commit 2e964c18).

## Checks before training
- Cell: verifier bcc lattice vectors L = s * [[-.5,.5,.5],[.5,-.5,.5],[.5,.5,-.5]], rs units inside the code.
- The 27-electron polarized bcc Fermi sea is open shell: 1 + 12 + 6, then 8 of the 24 plane waves of the |k|^2 = 3 shell (verifier occupied_k order).
- Bare Slater kinetic energy equals sum |k|^2 / 2 to 4.5e-16 Ha (rs 30).
- Potential: the local energy calls the verifier's own Ewald (qrec_verify.continuum.Ewald, v1.14.3) directly, so it agrees by construction.
- Kinetic estimator (reverse-over-reverse) matches jax.hessian to 1e-11 uHa/e after fixing a missing factor 1/2 found by the finite-difference check (fd2.py).
- Parallel-spin cusp: pair term slope +rs/4 per rs-unit (repulsive); periodic to 7e-15.
- Distances use minimum images with a C2 cutoff at 0.98 of half the nearest lattice-vector length.

## rs 30 (listed -22541(5), projected -22562 uHa/e)
Slater-Jastrow-backflow, three-body terms frozen at zero (with them free, SR blew up: ckpt/t30_blowup_incl3body).
Capped SR, CAP 0.3, 64 chains x 4 draws. Training energies are noisy (+-80 to 130). The candidate is the parameter vector before update 14 (scan/b_it14.npz), not the average stored in the checkpoint.

Independent VMC (vmc.py, 64 chains):
| state | start | E (uHa/e) | split R-hat E |
|---|---|---:|---:|
| initial (cusp only) | uniform | -22167.3 +- 45.3 | 1.028 |
| it14, seed 5, 16 draws | uniform | -22612.7 +- 44.9 | 1.042 |
| it14, seed 9, 24 draws | uniform | -22691.7 +- 30.2 | 1.013 |
| it14, seed 9, 24 draws | crowded 0.3 | -22700.0 +- 30.9 | 1.020 |
| it14, seed 9, 24 draws | crowded 0.15 | -22671.6 +- 33.4 | 1.040 |
| it13 / it15 | uniform | -22405.7 +- 39.4 / -22414.5 +- 45.1 | 1.012 / 1.046 |

it14 is about 70 to 150 uHa/e below the listed value in our own sampling, and the crowded starts agree with the uniform start. The neighbouring iterates it13 and it15 are above the listed value, so the gain is not yet shown to be stable; more independent samples are needed.
Packaged JAX state: packaged/state.py + packaged/bcc27_rs30_it14.npz. logpsi-check passed (max dlog 1.6e-13).
Verifier v1.14.3 score, seed 1: started 07:07 ET (packaged/prog.txt); not finished at checkpoint time.

## Not done
rs 70, 90, 10, 50 and the optional rs 5, 2, 3; crystal-orbital test at rs 70, 90; three-body terms.

## Follow-up, 2026-12-24 07:14-08:05 ET: the rs 30 gain was a kinetic-energy bug

Verifier v1.14.3 score of `packaged/bcc27_rs30_it14.npz`, seed 1 (`packaged/score_rs30_seed1.json`): finished 07:22 ET.
It stopped on its time cap (`--max-hours 0.2`, `stop: time`) after 16,384 of 65,536 samples.
E = -21354.2 +- 16.7 uHa/e, status fail, qualified false. Listed -22541(5), so this is 1187 uHa/e above it.
Sampling gates: rhat warn (max split R-hat 1.037), ess warn, all others pass, modes pass.
Physics gates: `kinetic_paths` fail (revrev vs finite differences of psi: largest relative 1.02, mean 0.07357 vs 0.06120 Ha) and `continuity` fail (4.39e-5, tol 1e-6). The other physics gates pass.

Cause: `make_local` computed T = -0.5 * C.K * (...), but C.K = 5e5/N/rs^2 already includes the 1/2, so our local energy carried half the kinetic energy.
The earlier bare-Slater check (check_h.py) used jax.hessian directly, not `make_local`, so it missed this.
On the same 512 configurations, the verifier's revrev local energy was exactly 2.00000 times our kinetic part, and the potentials agreed to 0.000 (diag/vloc2.log).
After the fix (bcc27.py and packaged/bcc27.py), our local energy equals the verifier's revrev value to 3e-11 (diag/vloc.py on diag/it14_fixed.npz). logpsi-check still passes (1.6e-13).

Own VMC with the fixed local energy, 32 chains x 24 draws (uHa/e):
| state | start | E |
|---|---|---:|
| cusp only (it0) | uniform | -20915.5 +- 59.6 |
| it13 | uniform | -21113.2 +- 52.8 |
| it14 | uniform | -21370.2 +- 35.8 |
| it14 | crowded 0.3 | -21344.2 +- 52.0 |
| it14 | crowded 0.15 | -21345.4 +- 46.6 |
| it15 | uniform | -21108.8 +- 45.6 |

it14 really is about 260 uHa/e below it13 and it15, but every state is above the listed value. With the fixed energy, the it14 parameters also give a larger kinetic energy (2715 vs about 2560 uHa/e halved-scale comparison in diag), so it14 trades kinetic energy for a lower potential.
The small jumps behind the continuity failure sit on the minimum-image switch planes: log|psi| jumps by up to 6e-3 on random configurations (smooth6.py), and the determinant sees the jump through backflow (smooth6.py). On |psi|^2 samples the jumps are <= 2.4e-5 (jumps.py). These jumps also spoil the finite-difference kinetic energy (kincmp.py, outl.py).

rs 50: train_d.py (damped SR, damp 0.05, CAP 0.008, 16 MH re-equilibration sweeps, cusp and three-body frozen), warm start from it14, 40 rounds (rs/d50.log). This ran with the buggy kinetic energy, and the training energy stayed near -14400 (listed -14478). Not evaluated with the fixed energy. rs 70, 90, 10 and the crystal-orbital test were not started.
