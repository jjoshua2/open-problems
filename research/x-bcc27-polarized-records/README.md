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
