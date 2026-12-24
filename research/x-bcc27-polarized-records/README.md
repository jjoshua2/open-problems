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

## Follow-up, 2026-12-24 08:04-08:42 ET: boundary continuity fixed; rs 30 SR run did not improve

### Cause of the boundary jumps
The minimum image was taken by rounding fractional coordinates. That picks the image inside the centred primitive
parallelepiped, whose faces for this bcc cell are at 2.154 rs units, while half the nearest lattice vector (the
Wigner-Seitz inradius) is 2.638. The cutoffs (RC 2.586 and the cusp cutoff L/2 = 2.418) reached past 2.154, so pair
terms were nonzero where the image switched. The fix in `bcc27.py`: wrap the displacement into the primitive cell, then
take the nearest of the 27 neighbour images (checked equal to a 729-image search on 1e5 random displacements), and taper
every real-space pair term (cusp Jastrow, pair Jastrow, backflow envelope, three-body envelope) with (1-(r/rc)^2)^3,
rc = 0.95 x 2.6383 = 2.5064. The old code is kept as `bcc27_old_fracround.py`.

### Checks before training (verifier v1.14.3 gate code, seed 1)
Boundary-jump test (`gatecheck.py`): max |d psi| / max|psi| across 2700 crossings of the parallelepiped faces and the
WS faces, at offsets 1e-6, 1e-8, 1e-10:
| state | 1e-6 | 1e-8 | 1e-10 |
|---|---|---|---|
| old code, it14 parameters | 3.780e-4 | 3.764e-4 | 3.764e-4 (a real jump) |
| new code, it14 parameters | 1.095e-5 | 1.095e-7 | 1.095e-9 (falls with the offset: continuous) |
| new code, it14 + random three-body terms | 2.752e-5 | 2.752e-7 | 2.752e-9 (continuous) |
The extrapolated jump is below 1e-10 in both new-code cases.

Verifier gates on the new code:
- it14 parameters: continuity PASS 1.67e-11, gradient PASS 3.58, antisymmetry PASS, twist PASS 1.1e-12;
  kinetic_paths PASS (largest relative 3.99e-8, mean gap 2.5e-9), kinetic_estimators PASS (`kincheck.py`, 64 samples).
- it14 + three-body: continuity PASS 3.47e-11, gradient PASS 8.05, antisymmetry PASS, twist PASS;
  kinetic_paths PASS (largest relative 4.59e-8), kinetic_estimators PASS.
- Local energy: `make_local` equals the verifier's revrev local energy to 1.5e-10 uHa/e on 32 configurations
  (means -21178.50 both), and the verifier's fdpsi energy agrees to 0.0017 at most (`eloc_check.py`).
Note: the earlier verifier continuity value 4.39e-5 was measured on sampled paths; on the 16 uniform configurations
used here the old code also passes the continuity gate (1.67e-11), so the direct switch-plane test above is the check
that separates the two versions.

### rs 30 training with the smooth ansatz (`train_sr.py`)
SVD-truncated damped SR: S eigenmodes below 1e-3 of the largest dropped, damp 0.03, CAP 0.01 on the 99.9th percentile
of |d log|psi||, reweighted line search (scales 1, 1/2, 1/4, 1/8; accept if ESS > 0.5 and the reweighted energy is
below the current mean), 16 chains x 8 draws, start = old it14 parameters. 8 rounds (`sr/t30.log`):
training energies -21430, -21476, -21477, -21358, -21406, -21400, -21376, -21274 uHa/e (+-100 to 130).
No improvement. Only 8 of 65 modes survive the 1e-3 cut, and the raw SR direction changes log|psi| by about 2000-3000
at its 99.9th percentile, so the cap shrinks every step to about 3e-6 to 6e-6 and the parameters hardly move.
The three-body parameters start at zero, where their gradients vanish (the three-body term is quadratic in them), so
they stay near zero (0.001). Peak RSS of this run was about 1.9 GB, above the 1.3 GB target.
The start itself, old it14 parameters under the new distances, gives about -21180 uHa/e (eloc_check), above the listed
-22541(5).

Not done: independent VMC and crowded starts of a trained state (none improved), rs 50, 70, 90, 10, crystal orbitals,
verifier score of a new state. No record beaten.

Next: rescale the SR direction (for example by parameter standard deviations, or a larger cap with the line search
rejecting bad steps), start three-body parameters away from zero, and keep RSS down (fewer draws).

## Follow-up, 2026-12-24 08:39-09:20 ET: column-normalized SR, fluid vs crystal orbitals

### Crystal-orbital bug
`sites()` built the 27 crystal sites as g @ A with A the supercell vectors, so all 27 Gaussians sat on one site
(1 unique site of 27). Fixed to g @ (A/3): 27 distinct primitive bcc sites, nearest-site distance 1.7589 rs units.
Crystal results before this fix are meaningless.

### SR change (`train_sr.py`)
Column-normalized O (scale_k = sqrt(mean O_k^2 + 1e-6)), SVD cut 1e-5, damp 0.03, step cap q99.9(d log|psi|) <= 0.5 and
sqrt(dx^T S dx) <= 0.3, reweighted line search over scales 1 ... 1/128 (ESS > 0.5 and lower reweighted E), 16 chains x 4 draws.
Peak RSS about 1.3-1.45 GB, still above the 1.2 GB target.

### Unoptimized starts, own VMC, 16 chains (uHa/e)
| rs | fluid (old it14 params, new distances) | crystal (cusp only, fixed sites) | listed |
|---|---|---|---|
| 30 | -21489.5 +- 69.4 | -21185.5 +- 50.4 | -22541(5) |
| 70 | -10291.3 +- 18.8 | -10320.1 +- 17.1 (R-hat 1.21) | -10693(3) |
The unoptimized crystal is not dramatically lower than the fluid at rs 30 or 70.

Starting three-body parameters at +-0.02 raised the rs 30 energy from about -21340 to -15822 at round 1; training then
recovered. Later runs started three-body terms at zero.

### Training and independent VMC (32 chains x 16 draws), uHa/e
rs 30 fluid, from old it14 parameters: 34 rounds, best independent value it32 (parameters before update 33).
| state | start | E | split R-hat |
|---|---|---:|---:|
| it21 | uniform | -22319.6 +- 23.8 | 1.007 |
| it23 | uniform | -22325.7 +- 16.3 | 1.007 |
| it24 | uniform | -22362.9 +- 12.4 | 0.994 |
| it24 | crowded 0.3 | -22369.3 +- 14.1 | 1.000 |
| it32 | uniform | -22426.99 +- 10.0 | 0.980 |
| it32 | crowded 0.15 | -22410.2 +- 11.9 | 1.010 |
Listed -22541(5). it32 is 114 above the listed value.

rs 70 crystal, from scratch: training -10339, -10417, -10389, -10458, -10514, then unstable (-10944 +- 679, -8493 +- 1424, -6755 +- 1781).
Independent VMC: it4 -10471.6 +- 8.4 (R-hat 1.22), it5 +2109 +- 1560 (broken). Worse than the fluid.

rs 70 fluid, warm start from rs 30 it24: start -10598.3 +- 5.1; trained it11 -10634.4 +- 4.5, it12 -10634.1 +- 3.2,
it13 -10617.8 +- 7.2 (R-hat 1.02-1.03). Listed -10693(3). Best is 59 above.

rs 50 fluid, warm start from rs 30 it24: start -14383.1 +- 8.0 (listed -14478(4)); training stayed near -14400 to -14430,
then jumped to about -13000 at rounds 17-18. Not better than the start.

rs 90 and rs 10, rs 30 it24 parameters transferred: rs 90 -8417.9 +- 4.8 (listed -8496(1)); rs 10 -47778.6 +- 147.4 (listed -50320(5)).

No state is below its listed value. No verifier run was launched. Dense rs 1, 2, 5 and Claude's branch were not checked.

## Pivot check, 2026-12-24 09:18-09:25 ET: dense rows and Claude's theory states

Claude's `research/gas-pair-amplitude` was copied read-only from `fork/claude/project-thread-lvyxf2` at `bb432ce7`
(local copy only, nothing pushed to that branch). `theory/derive.py bcc 27 0 <rs>` stops with
`closed shells only, N_dn = N_up or 0` for rs = 0.2, 0.5, 1, 2, 3 and 5, and `bcc 27 27 1` is rejected too
(`dense/derive_bcc27.log`). For comparison, `derive.py sc 27 0 1` runs and writes a state.

Reason (`dense/shells.py`, using derive.py's own reciprocal-vector list): the bcc primitive cell has an fcc reciprocal
lattice with shells |n|^2 = 0: 1, 2: 12, 4: 6, 6: 24, so 1 + 12 + 6 = 19 and the |n|^2 = 6 shell holds 8 of its 24 waves
at 27 electrons. The 27th and 28th waves both have |n|^2 = 6, so the Fermi sea is open. The verifier agrees
(`occupied_k` reports the cell as open shell). For sc, 27 = 1 + 6 + 12 + 8 is closed (27th wave |n|^2 = 4, 28th |n|^2 = 5).

So no theory states were generated for the dense bcc_27_P_27_0 rows, and they were not measured here.
