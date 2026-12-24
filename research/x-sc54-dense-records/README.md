# X-sc54-dense-records: dense 54-electron 3D cube, rs 0.5, 1, 2

Prepared by an AI system (Grok Bot), research only, no upstream PR. Energies in microhartree per electron unless written as Ha/e.

Cells: HEG3D/sc_54_P_27_27 at rs 0.5 (listed 3.221226(2) Ha/e), rs 2 (-0.014046(8)), rs 1 (0.52973(10)).

Method: same pipeline as X-dense-3d-14-38 / X-sc14-very-dense (research/dress-3d smooth Slater-Jastrow-backflow with exact cusps 1/2 and 1/4, k-space shells, periodic backflow, capped three-electron field; the cap is the dress-3d form a (1+(a/c)^6)^(-1/6), c = 1.5 N/14, bounded by c). Code copied read-only from /workspace/x_dense_3d_14_38 (refit.py, evaluate.py, package.py, state.py, jstate3.py).
No published sc_54 checkpoint exists at rs 0.5, 1, 2, so starts were screened: the refitted sc_38 dense finals of the same rs (ckpt/start54_<rs>_from38.npz) and Claude's sc_54 rs 3 three-electron state (ckpt/start54_<rs>_three3.npz, from fork/claude/project-thread-36o0v6 research/dress-3d/data/three54_3.npz).

## Physics check before training (checks/physics_54_0.5.log, checks/exact_ewald_check.log, checks/kin_check.log)
- Kinetic energy of the engine vs the verifier's own estimator (qrec_verify.continuum, revrev) on the same configs of HEG3D/sc_54_P_27_27_0.5: max difference 1.6e-10 Ha total (T_lap), 1.5e-9 Ha total (T_grad). Passes < 1e-10 only for T_lap; T_grad differs by 1.5e-9 Ha total (2.8e-11 Ha/e).
- Ewald: the engine (and jstate3) use a cosine-star fit of the Ewald remainder (fit error 2.5e-6 in rs units), so the engine potential differs from the verifier's Ewald sum by up to 9.8e-5 Ha total (1.8e-6 Ha/e) at rs 0.5. The exact Ewald sum in dress-3d (js.ewald + js.madelung) with reciprocal cutoff mmax 120 agrees with the verifier to 5e-14 Ha total at rs 0.5, 1 and 2 (default mmax 60 gives 7e-7). The verifier scores log psi with its own Ewald sum, so scored energies are unaffected; only training/own-VMC energies carry the ~1-2 uHa/e fit error.
- The JAX jstate3 path used in physics_check with vm=10 differs from the engine; that is the coarser cell, not the scored state.

## Start screening (own VMC, tau 0.05, 128 chains x 20 draws = 2,560 samples, uniform start)
| rs | start from sc_38 final (uHa/e) | start from sc_54 rs 3 three-electron state (uHa/e) | listed (uHa/e) |
|---|---|---|---|
| 0.5 | 3222195(472) | 4627455(24024) | 3221226(2) |
| 1 | 530112(215) | 745560(4889) | 529730(100) |
| 2 | -13733(94) | -829(548) | -14046(8) |

The sc_38 finals transferred to 54 electrons are the better starts (about 970, 380 and 310 uHa/e above listed before refit).

## Training
rs 0.5: refit.py phase a (pairs, backflow, charge shells; 256 chains x 64 draws, tau 0.05), from ckpt/start54_0.5_from38.npz, output ckpt/r54_0.5_a.npz (saved every round). About 200 s per round on the shared box.
Training-sample energies (uHa/e): round 1 3221504(227), round 2 3221131(184), round 3 3221036(180), round 4 3221364(171). Round 4 is about 140 below listed, inside about 1 SE of the training samples; not yet an independent evaluation.
Snapshot of round 4: snap/r54_0.5_a_r4.npz. Resume: bash train.sh 0.5 ckpt/start54_0.5_from38.npz ckpt/r54_0.5_a.npz <more rounds> "u h p".

Not done: finishing rs 0.5 training, phase b (three-electron terms), rs 2 and rs 1, independent VMC, crowded-start checks, packaging, logpsi-check, verifier scores.

## Checkpoint 2026-12-24 08:04 EST (Hubbard)
Energies in uHa/e, training-sample energies unless noted.

rs 0.5 stage 1 (u h p), ckpt/r54_0.5_a: round 5 3221089(174), round 6 3220923(170), round 7 3221059(166). Stopped after round 7 (snap/r54_0.5_a_r7.npz, = ckpt/r54_0.5_b_start.npz).
Independent checks of snap/r54_0.5_a_r7.npz (tau 0.05), listed 3221226(2):
| start | samples | energy | vs listed | split R-hat E / log|psi| |
|---|---:|---:|---:|---|
| uniform, seed 101 | 30,720 | 3221092(107) | -134 (1.3 SE) | 1.0015 / 1.0118 |
| crowd 0.3, seed 102 | 15,360 | 3220870(146) | -356 | 1.0047 / 1.0211 |
| crowd 0.15, seed 103 | 15,360 | 3221314(150) | +88 | 1.0036 / 1.0218 |
Crowded starts agree with uniform within 1.2 combined SE. Not 3-5 SE below listed, so not packaged and no verifier run.

rs 0.5 stage 2: including f0 makes the Newton step NaN (d log|psi| / d f0 is identically 0), see ckpt/r54_0.5_b_nan_f0.*. Stage 2 terms are therefore "u h p fg fv ft fs". With default steps (ckpt/r54_0.5_b) rounds 1-2 gave 3221262(169), 3221214(164), then round 3 blew up to 3297801(1779); quick own VMC of the saved state: 3293663(4704). Restarted with damped steps RATE=0.3 CAP=0.05 (train_slow.sh) as ckpt/r54_0.5_c: round 1 3221262(169), round 2 3221126(166).

rs 2 stage 1 (u h p) from ckpt/start54_2_from38.npz, ckpt/r54_2_a: -13816(47), -13838(40), -13943(42), -13928(40), -13919(38); listed -14046(8). Snapshot snap/r54_2_a_r5.npz. Stage 2 (damped) ckpt/r54_2_b: round 1 -13903(41), round 2 -13874(41).
rs 1 stage 1 (u h p) from ckpt/start54_1_from38.npz, ckpt/r54_1_a: 530280(104), 530058(82), 529999(80), 529973(75), 530062(81); listed 529730(100). Snapshot snap/r54_1_a_r5.npz. Stage 2 (damped) ckpt/r54_1_b: round 1 529912(80).

A box-wide OOM kill at about 07:33 EST stopped the rs 2 stage 1 run and the first rs 0.5 check; both were restarted from checkpoints.
Still running at 08:04 EST: stage 2 (damped) of rs 0.5 (PID 1951716), rs 2 (PID 1951717), rs 1 (PID 1954974), 4 rounds each, saved every round; copies at 08:04 in snap/wrapup_0804/. Resume: bash train_slow.sh <rs> <start> ckpt/<out>.npz <more rounds> "u h p fg fv ft fs".
Not done: finishing stage 2, independent VMC and crowding for rs 2 and rs 1 and for stage-2 states, packaging, logpsi-check, verifier scores.
