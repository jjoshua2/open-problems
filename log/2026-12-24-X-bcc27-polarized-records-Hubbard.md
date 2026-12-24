---
item: X-bcc27-polarized-records
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/bcc_27_P_27_0_30 (polarized 3D bcc, 27 electrons, rs 30)
outcome: inconclusive
evidence: own sampling
branch: hubbard-x-bcc27-polarized-records-20261224
commit: 0809b661492caf5b4bdb9673dbbae9018888ad82
pr: none
---

**What I tried:** Slater-Jastrow-backflow for the untouched polarized bcc 27-electron cell, with smooth minimum-image distances (C2 cutoff), repulsive parallel-spin cusp, periodic pair and k-space Jastrow, periodic backflow. Three-body terms were coded with the per-electron 2 tanh(w/2) cap but kept at zero: with them free, capped SR blew up. Checked before training: bare Slater kinetic energy equals sum |k|^2/2 to 4.5e-16 Ha; the potential is the verifier's own Ewald (v1.14.3); the kinetic estimator matched jax.hessian after a missing factor 1/2 was fixed. The Fermi sea is open shell (8 of 24 plane waves in the third shell).

**Result:** rs 30, listed -22541(5) uHa/e, projected -22562. Candidate = parameters before SR update 14 (scan/b_it14.npz). Own VMC, 64 chains: -22612.7 +- 44.9 (seed 5) and -22691.7 +- 30.2 (seed 9, split R-hat 1.013). Crowded starts: 0.3 gave -22700.0 +- 30.9, 0.15 gave -22671.6 +- 33.4, consistent with uniform. About 70 to 150 uHa/e below the listed value in our own sampling, but the neighbouring iterates gave -22405.7 +- 39.4 (it13) and -22414.5 +- 45.1 (it15), so the candidate is fragile. Initial cusp-only state: -22167.3 +- 45.3. Packaged JAX state passed logpsi-check (1.6e-13). Verifier v1.14.3 seed 1 started at 07:07 ET and had not finished at checkpoint time. Outcome inconclusive until the verifier and more samples settle it.

**Checks that failed or were skipped:** verifier score not finished; rs 70, 90, 10, 50, 5, 2, 3 not started; crystal orbitals not tested.

**Why it worked or failed, if known:** SR steps were large and noisy (training errors 80-130 uHa/e), so good iterates sit between bad ones.

**Worth retrying under other conditions?** Yes: rerun VMC of it14 with more samples, finish the verifier, then smaller SR steps with three-body terms added slowly, and warm-start the other rs.

**Does it replace anything?** No.


## Follow-up 2026-12-24 07:14-08:05 ET (Hubbard)

Branch hubbard-x-bcc27-polarized-records-20261224, commit 1191ba94d81c39bbfd4be64935af499e5a2a98d9.

**Result:** the rs 30 gain reported at the last checkpoint was wrong. Our local energy (`make_local`) had an extra factor 1/2 on the kinetic energy: it computed -0.5 * C.K, and C.K = 5e5/N/rs^2 already contains the 1/2. The bare-Slater check used jax.hessian, not `make_local`, so it did not catch this.

Verifier v1.14.3, seed 1, on bcc27_rs30_it14.npz (packaged/score_rs30_seed1.json): E = -21354.2 +- 16.7 uHa/e against listed -22541(5). status fail, qualified false. It stopped on the time cap (`--max-hours 0.2`) after 16,384 of 65,536 samples. R-hat warn (1.037), ess warn. Physics gates `kinetic_paths` fail and `continuity` fail (4.39e-5 > 1e-6).

Evidence for the bug: on the same configurations, the verifier's revrev kinetic energy was exactly 2.00000 times ours, and the potentials agreed. After the fix, our local energy matches the verifier's to 3e-11.

Own VMC with the fixed energy (uHa/e): cusp only -20915.5 +- 59.6; it13 -21113.2 +- 52.8; it14 -21370.2 +- 35.8 (crowded 0.3: -21344.2 +- 52.0; crowded 0.15: -21345.4 +- 46.6); it15 -21108.8 +- 45.6. it14 is genuinely about 260 below its neighbours, but it is about 1170 above the listed value. Evidence: our own sampling plus our own verifier run.

The continuity failure comes from small jumps of log|psi| on the minimum-image switch planes, which reach the determinant through backflow. These jumps also spoil the finite-difference kinetic energy.

rs 50: 40 rounds of damped SR from it14 (train_d.py), run with the buggy kinetic energy. Training energy stayed near -14400 (listed -14478). Not re-evaluated. rs 70, 90 and 10 not started.


## Follow-up 2026-12-24 08:04-08:42 ET (Hubbard)

Branch hubbard-x-bcc27-polarized-records-20261224, commit acddd04f74a08147292a05c49880d744dce75826.

**Boundary continuity fixed.** The jumps came from the minimum image: rounding fractional coordinates switches images at the faces of the centred primitive parallelepiped (2.154 rs units), which lie inside the cutoffs (2.586 and 2.418), while the Wigner-Seitz inradius is 2.6383. Now the displacement is wrapped into the cell and the nearest of the 27 neighbour images is taken, and all real-space pair terms (cusp, pair Jastrow, backflow and three-body envelopes) are tapered with (1-(r/rc)^2)^3 at rc = 0.95 x 2.6383 = 2.5064.

Direct test across 2700 switch-plane crossings, max |d psi|/max|psi| at offsets 1e-6 / 1e-8 / 1e-10: old code 3.78e-4 / 3.76e-4 / 3.76e-4 (a real jump); new code, it14 parameters 1.10e-5 / 1.10e-7 / 1.10e-9; new code with three-body terms 2.75e-5 / 2.75e-7 / 2.75e-9. The new-code differences fall in proportion to the offset, so there is no jump.

Verifier v1.14.3 gate code on the new ansatz: continuity PASS (1.67e-11 for it14 parameters, 3.47e-11 with three-body), kinetic_paths PASS (largest relative 4.0e-8 and 4.6e-8), kinetic_estimators, gradient, antisymmetry and twist PASS. make_local equals the verifier revrev local energy to 1.5e-10 uHa/e.

**rs 30 training (SVD-truncated damped SR, damp 0.03, CAP 0.01, reweighted line search, 16 chains x 8 draws), started from the old it14 parameters:** 8 rounds, training energies -21430 to -21274 uHa/e (+-100 to 130), no improvement; listed -22541(5). Only 8 of 65 S modes pass the 1e-3 cut, the raw direction changes log|psi| by 2000-3000, so the cap shrinks steps to ~3e-6 and parameters barely move. Three-body parameters start at zero, where their gradients vanish, and stay near zero. Peak RSS about 1.9 GB, above the 1.3 GB target. The start (old it14 parameters with the new distances) is about -21180 uHa/e.

Not done: independent VMC and crowded-start checks of a trained state, rs 50, 70, 90, 10, crystal orbitals, a new verifier score. No record beaten. Evidence: research only plus gate checks.

Next: rescale the SR step (parameter-std scaling or a larger cap with line-search rejection), start three-body terms away from zero, fewer draws to cut memory.


## Follow-up 2026-12-24 08:39-09:20 ET (Hubbard)

Branch hubbard-x-bcc27-polarized-records-20261224, commit 31f3f6f7c5fec5bc36a4c015df42680e03f8f061.

**Crystal-orbital bug:** `sites()` placed the 27 crystal Gaussians at g @ A (supercell vectors), so all 27 were on one site. Fixed to g @ (A/3), the primitive bcc sites. Crystal results below use the fix.

**SR:** column-normalized O, SVD cut 1e-5, damp 0.03, caps q99.9 <= 0.5 and sqrt(dx^T S dx) <= 0.3, reweighted line search with scales down to 1/128, 16 chains x 4 draws. Peak RSS about 1.3-1.45 GB. Starting three-body parameters at +-0.02 raised rs 30 from about -21340 to -15822 at the first round, so later runs started them at zero.

Unoptimized starts (uHa/e): rs 30 fluid -21489.5 +- 69.4, crystal -21185.5 +- 50.4; rs 70 fluid -10291.3 +- 18.8, crystal -10320.1 +- 17.1 (R-hat 1.21). The crystal is not dramatically lower.

Independent VMC, 32 chains x 16 draws (uHa/e), own sampling:
- rs 30 fluid, best it32: -22426.99 +- 10.0 uniform, -22410.2 +- 11.9 crowded 0.15; it24 -22362.9 +- 12.4 uniform, -22369.3 +- 14.1 crowded 0.3. Listed -22541(5).
- rs 70 fluid, warm start from rs 30: start -10598.3 +- 5.1; it11 -10634.4 +- 4.5; it12 -10634.1 +- 3.2; it13 -10617.8 +- 7.2. Listed -10693(3).
- rs 70 crystal: it4 -10471.6 +- 8.4 (R-hat 1.22); training became unstable after round 5; it5 +2109 +- 1560.
- rs 50 fluid, warm start: -14383.1 +- 8.0; training did not improve and later destabilized. Listed -14478(4).
- rs 90 transferred: -8417.9 +- 4.8, listed -8496(1). rs 10 transferred: -47778.6 +- 147.4, listed -50320(5).

No state is below its listed value. No verifier run. Dense rs 1, 2, 5 not checked. Outcome: no record beaten.


## Pivot check 2026-12-24 09:18-09:25 ET (Hubbard): dense rows

Branch hubbard-x-bcc27-polarized-records-20261224, commit 82d9fe57f14c24ce92011f1cbee5113c547933ab.

Claude's `research/gas-pair-amplitude` was copied read-only from `fork/claude/project-thread-lvyxf2` at bb432ce7. `theory/derive.py bcc 27 0 <rs>` exits with `closed shells only, N_dn = N_up or 0` for rs = 0.2, 0.5, 1, 2, 3 and 5; `bcc 27 27 1` is rejected too. `derive.py sc 27 0 1` runs.

Reason: for the bcc primitive cell (fcc reciprocal lattice) the shells are |n|^2 = 0: 1, 2: 12, 4: 6, 6: 24. So 19 states fill the first three shells and 27 electrons take 8 of the 24 waves of |n|^2 = 6. The 27th and 28th waves have the same |n|^2, so the cell is open shell, as the verifier's occupied_k also reports. sc 27 0 is closed (1 + 6 + 12 + 8).

No theory states were generated and the dense bcc_27 rows were not measured. Evidence: research only.

**Summary of this item:** rs 30-90 with the smooth Slater-Jastrow-backflow ansatz plateau above the listed values: best own VMC rs 30 -22427.0 +- 10.0 [-22541(5)], rs 70 -10634.4 +- 4.5 [-10693(3)], rs 50 -14383.1 +- 8.0 [-14478(4)], rs 90 -8417.9 +- 4.8 [-8496(1)], rs 10 -47778.6 +- 147 [-50320(5)]. No record beaten. The earlier apparent rs 30 gain came from a halved kinetic energy.
