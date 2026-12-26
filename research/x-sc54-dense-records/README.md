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

## Checkpoint 2026-12-24 08:50 EST (Hubbard)
Energies in uHa/e, training-sample energies unless noted. Listed: rs 0.5 3221226(2), rs 1 529730(100), rs 2 -14046(8).

Box-wide OOM kills at about 08:17-08:21 EST (other agents' bursts of 1.6-1.9 GB jobs) killed the rs 1 stage-2 run, the first stage-2 checks and the first extra-term runs. Everything was relaunched at 08:21 under checks/guard.sh, which waits for 2.5 GB free memory and restarts a job killed by OOM. Combined RSS of our jobs stayed below 1.2 GB.

Stage 2 (damped, u h p fg fv ft fs), 4 rounds:
- rs 0.5 ckpt/r54_0.5_c: 3221262(169), 3221126(166), 3221022(180), 3221020(168). Snapshot snap/r54_0.5_c_r4.npz.
- rs 2 ckpt/r54_2_b: -13903(41), -13874(41), -13952(44), -13887(44). Snapshot snap/r54_2_b_r4.npz.
- rs 1 ckpt/r54_1_b: 529912(80), 529976(85), 530147(83), 530004(94) (round 4 resumed after the OOM). Snapshot snap/r54_1_b_r4.npz, not yet evaluated independently.

Independent VMC of the stage-2 states (tau 0.05, seed 101, 256 chains x 120 draws = 30,720 samples, uniform start):
| rs | state | energy | vs listed | split R-hat E / log|psi| |
|---|---|---:|---:|---|
| 0.5 | snap/r54_0.5_c_r4.npz | 3221141(113) | -85 (0.8 SE) | 1.0016 / 1.0097 |
| 2 | snap/r54_2_b_r4.npz | -13806(25) | +240 above listed | 1.0009 / 1.0102 |
Stage 2 did not improve on stage 1 (rs 0.5 stage 1 round 7: 3221092(107)). Crowded-start checks (0.3, then 0.15) of both states were running at wrap-up (checks/eval_*_r4_crowd_*).

Extra terms (dress-3d keys ps = spin shells, orb = orbital weights / pairing, flow; the X-sc14-very-dense phase-b terms besides f0, which gives NaN steps here): damped refit "u h p ps fg fv ft fs orb flow", from the stage-2 round-4 states, ckpt/r54_0.5_d and ckpt/r54_2_c, running at wrap-up, 3 of 4 rounds done:
- rs 0.5: 3221223(174), 3220833(175), 3221041(176)
- rs 2: -13824(43), -13869(41), -13835(39)
No gain visible in training samples so far. Copies at 08:50 in snap/wrapup_0850/. Resume: bash checks/guard.sh td05 ; bash checks/guard.sh td2 (or train_slow.sh).

Claude's theory states (steering at 08:28): fork/claude/project-thread-lvyxf2 at 74829a0a, research/gas-pair-amplitude/states/theory/sc54_rs{0.5,1,2}.txt, copied read-only to theory/ with packed npz for qmbl-heg3d-pair-amplitude/state.py (theory/sc54_rs*.npz). The state uses 74 stars for U and Y, 12 for S and T, 12 three-electron shells and 24 lift classes. Engine ranges must be at least "59 59 12 12 7 4": with the 14-electron ranges "24 24 6 6 3 4" the engine silently drops stars and log psi changes by up to 4-10 (theory/rangecheck.sh, theory/v_*.txt); "59..." and "74 74 12 12 7 4" agree exactly, and larger ranges agree to 1e-12. The JAX state.py agrees with the engine at ranges 74 74 12 12 7 4 (median 4e-14). A 2,000-sample run with the truncated ranges gave rs 1 0.5299097(2044) Ha/e, which is not the full state. Full-state energies (engine ranges 74 74 12 12 7 4, 20,000 samples, seed 21, theory/run_theory.sh, logs in /workspace/x_sc54_dense/theory_eval) were still running at wrap-up, slowed by box load ~26.
Nothing packaged, no logpsi-check, no verifier run: no cell is more than 4-5 SE below listed.

Extra-term runs finished at 08:50 EST, round 4 training samples: rs 0.5 (ckpt/r54_0.5_d, snap/r54_0.5_d_r4.npz) 3221023(170); rs 2 (ckpt/r54_2_c, snap/r54_2_c_r4.npz) -13903(37). Not evaluated independently.

## Checkpoint 2026-12-24 09:40 EST (Hubbard): Claude's pair-motion theory states
Energies in uHa/e. Listed: rs 0.5 3221226(2), rs 1 529730(100), rs 2 -14046(8). Engine ranges 74 74 12 12 7 4 (full state). Logs: theory/eval/.

Stage-2 dress-3d crowded checks finished (15,360 samples each):
| rs | uniform | crowd 0.3 | crowd 0.15 |
|---|---:|---:|---:|
| 0.5 | 3221141(113) | 3221370(148) | 3221137(176) |
| 2 | -13806(25) | -13877(38) | -13892(33) |
Crowding is clean, but neither is below listed by more than 1 SE (rs 2 is above listed).

Claude theory states, own engine sampling, 4 independent runs of 2,000 samples each (seeds 5-8), inverse-variance combination:
| rs | runs | combined | vs listed |
|---|---|---:|---:|
| 0.5 | 3220660(285), 3220614(193), 3220671(255), 3220601(268) | 3220632(121) | 594 below, 4.9 SE |
| 1 | 529591(120), 529601(129), 529500(150), 529587(191) | 529573(71) | 157 below, 2.2 SE |
| 2 | -14142(80), -14262(94), -14116(86), -13964(68) | -14095(40) | 49 below, 1.2 SE (runs scatter, chi2/dof 2.4) |
All three are lower than our dress-3d refits. Longer 20,000-sample runs (seed 21) started at 08:42 were still running at 09:40.

Crowded starts of the theory states (theory/engine_crowd: Claude's energy program with walkers started in a box of edge c*L, 2,000 samples, seed 11):
| rs | crowd 0.3 | crowd 0.15 |
|---|---:|---:|
| 0.5 | 3220797(231) | 3220435(219) |
| 1 | 529360(157) | 529666(138) |
| 2 | -14253(82) | -14079(84) |
All within about 1.5 combined SE of the uniform results. The patched sampler reproduces the uniform result exactly when CROWD is unset (rs 1, 200 samples, seed 5: 0.5295737 both).

Packaged with qmbl-heg3d-pair-amplitude (copied to theory/qmbl-heg3d-pair-amplitude): theory/states/sc_54_P_27_27_<rs>/{params.npz,configs.npz}, configs from theory/make_configs.py. logpsi-check (verifier v1.14.3) passes on all three: max |d log|psi|| 4.1e-13, 2.6e-13, 3.0e-13, phase difference 0 (theory/verify/logpsi_<rs>.log).
Verifier score not started: another agent's op_verify score (sc_19 polarized rs 1) was running at 09:34-09:38, and scores run one at a time.

Short damped refit of the rs 0.5 theory state with Claude's trainer (ranges 74 74 12 12 7 4, all groups, damp 0.5, 2 steps, 4,000 samples) started 09:31, still running at 09:40; output refit/sc54_rs.txt and refit/sc54_rs.log in /workspace/x_sc54_dense/theory_eval (the script's file names lost the rs tag; fixed copy not yet made).

## Checkpoint 2026-12-24 10:16 EST (Hubbard): theory states with more samples
Energies in uHa/e, own sampling with Claude's engine, ranges 74 74 12 12 7 4. Listed: rs 0.5 3221226(2), rs 1 529730(100), rs 2 -14046(8). Logs and combination in theory/eval/ (combined_all.txt).

The 20,000-sample runs (seed 21) finished: rs 0.5 3220657(79), rs 1 529569(53), rs 2 -14162(23). The rs 2 run reports spread 6.35 of the linear factor (1+P), against 0.14-0.34 in the 2,000-sample runs; its energy agrees with the others.
Four more 2,000-sample runs (seeds 9, 12, 13, 14) for rs 1 and rs 2.
Inverse-variance combination of all runs:
| rs | runs | combined | vs listed | chi2/dof |
|---|---:|---:|---:|---:|
| 0.5 | 5 | 3220650(66) | 576 below, 8.7 SE | 0.02 |
| 1 | 9 | 529602(35) | 128 below, 3.7 SE | 0.91 |
| 2 | 9 | -14130(18) | 84 below, 4.8 SE | 1.86 |
Crowded-start checks (0.3, 0.15) from the previous checkpoint remain clean for all three.

rs 0.5 damped refit with Claude's trainer (2 steps, 4,000 samples, damp 0.5, 620 parameters): step 0 E 3220431(149), step 1 E 3220487(174), forecast gains 5 and 3 uHa/e per step, step scale 0.10. No improvement visible; the final evaluation step had not finished at 10:16. Saved state after step 0: theory/eval/refit/sc54_rs0.5_refit_after_step0.txt (the running job writes refit/sc54_rs.txt). The filename bug in refit_theory.sh is fixed.

Verifier: another agent's v1.14.3 score (sc_19 polarized rs 1) ran throughout, at 12,288 of 65,536 samples at 10:08, about 7.5 min per 1,024 samples. theory/verify/queue.sh waits until no op_verify score runs, then scores rs 0.5, 1, 2 one at a time with theory/verify/score.sh (seed 1); log theory/verify/queue.log.


## Final 2026-12-25 19:45 EST (Hubbard): short-budget v1.14.3 scores, claim done

Short-budget policy (approved 2026-12-24): verifier v1.14.3 `op_verify` score, seed 1, `--min-samples 8192`, all 9 physics gates. `theory/verify/score.sh` now defaults to `MIN_SAMPLES=8192` and quotes the rs tag (the old `$rs_seed1` expansion was empty); set `MIN_SAMPLES=65536` to revert to the full budget. Research only, no upstream PR.

Energies in Ha/e. All three: `qualified: True`, status `warn` only from short-budget sampling diagnostics, zero failed physics gates (madelung, kinetic_paths, kinetic_estimators, continuity, gradient, compression, repeat, antisymmetry, twist all pass).

| row | verifier energy | listed | below listed | z | sampling warnings | file |
|---|---:|---:|---:|---:|---|---|
| HEG3D/sc_54_P_27_27_0.5 | 3.22028013(1185) | 3.221226(2) | 945.9 uHa/e | 7.98 | rhat 1.0434, ess, modes | theory/verify/score_sc54_rs0.5_seed1_s8192.json |
| HEG3D/sc_54_P_27_27_1 | 0.52950791(663) | 0.52973(10) | 222.1 uHa/e | 3.31 | rhat 1.0492, ess, thermalisation, modes | theory/verify/score_sc54_rs1_seed1_s8192.json |
| HEG3D/sc_54_P_27_27_2 | -0.01409322(487) | -0.014046(8) | 47.2 uHa/e | 0.96 | rhat 1.0478, ess, tails, modes | theory/verify/score_sc54_rs2_seed1_s8192.json |

rs 2 is below listed, but the short-budget z is 0.96 (`beats_qmbl_bar: false`). Our own combined engine sampling was -14130(18) uHa/e, 84 uHa/e below listed (4.8 SE). Own verifier run, short budget. No upstream PR.
