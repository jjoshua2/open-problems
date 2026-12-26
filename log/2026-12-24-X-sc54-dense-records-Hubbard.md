---
item: X-sc54-dense-records
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_54_P_27_27 rs 0.5, 1, 2
outcome: helped
evidence: own verifier run
branch: hubbard-x-sc54-dense-records-20261224
commit: d8a766ff605014c4d3138b2d3538b5a0cb42fa2b
pr: none (research only)
---

**What I tried:** Same pipeline as X-dense-3d-14-38 and X-sc14-very-dense: the smooth Slater-Jastrow-backflow state of research/dress-3d (exact cusps, k-space shells, periodic backflow, capped three-electron field), refitted by the checkpointed damped Newton method. No published sc_54 checkpoint exists at rs 0.5, 1 or 2, so two starts were screened with short own VMC (2,560 samples): the refitted sc_38 dense final of the same rs, and Claude's sc_54 rs 3 three-electron state.

**Result (checkpoint, claim stays open):**
- Start screening, uHa/e: from the sc_38 final, rs 0.5 3222195(472) (listed 3221226), rs 1 530112(215) (listed 529730), rs 2 -13733(94) (listed -14046). From the sc_54 rs 3 state: 4627455(24024), 745560(4889), -829(548). The sc_38 starts are better, but all start above the listed value.
- rs 0.5 refit, phase a (pairs, backflow, charge shells), training samples: round 1 3221504(227), round 2 3221131(184), round 3 3221036(180), round 4 3221364(171). About 140 below listed after round 4, within about 1 SE; no independent evaluation yet. About 200 s per round.
- Physics check on HEG3D/sc_54_P_27_27_0.5: the engine kinetic energy agrees with the verifier's own estimator to 1.6e-10 Ha total (T_lap) and 1.5e-9 Ha total (T_grad). The engine potential is a cosine-star fit of the Ewald remainder and differs from the verifier's Ewald sum by up to 9.8e-5 Ha total (1.8 uHa/e) at rs 0.5; the exact Ewald sum of dress-3d with reciprocal cutoff 120 agrees with the verifier to 5e-14 Ha total at rs 0.5, 1 and 2. Verifier scores use the verifier's own Ewald sum.

**Checks that failed or were skipped:** independent VMC, crowded starts, packaging, logpsi-check and verifier scores not run. rs 2 and rs 1 not trained.

**Checkpoint state:** rs 0.5 phase a running in the background, ckpt/r54_0.5_a.npz saved every round; snapshot of round 4 in snap/r54_0.5_a_r4.npz. Resume with train.sh (research/x-sc54-dense-records/train.sh 0.5 ckpt/start54_0.5_from38.npz ckpt/r54_0.5_a.npz rounds "u h p"). Starts for rs 1 and 2: ckpt/start54_<rs>_from38.npz.

**Worth retrying under other conditions?** Continue the refit; phase b with three-electron terms afterwards.

## Checkpoint 2026-12-24 08:04 EST (commit 1a74d71f, claim stays open)
Energies in uHa/e.

- rs 0.5 stage 1 (u h p): round 5 3221089(174), round 6 3220923(170), round 7 3221059(166), training samples. Stopped after round 7.
- rs 0.5 independent checks of the round-7 state (tau 0.05), listed 3221226(2): uniform seed 101, 30,720 samples: 3221092(107), 134 below listed (1.3 SE). Crowd 0.3 seed 102, 15,360 samples: 3220870(146). Crowd 0.15 seed 103, 15,360 samples: 3221314(150). Crowded starts within 1.2 combined SE of uniform. Split R-hat 1.0015-1.0047 (energy). Not 3-5 SE below listed, so not packaged; no logpsi-check or verifier run.
- rs 0.5 stage 2: with f0 among the terms the Newton step is NaN (the derivative with respect to f0 is identically zero), and the next round gives NaN energies. Stage 2 terms used: u h p fg fv ft fs. With default steps, rounds 1-2 gave 3221262(169), 3221214(164), then round 3 jumped to 3297801(1779); quick own VMC of that saved state 3293663(4704). Restarted with damped steps (RATE 0.3, CAP 0.05): round 1 3221262(169), round 2 3221126(166).
- rs 2 stage 1 (u h p), training samples: -13816(47), -13838(40), -13943(42), -13928(40), -13919(38), about 127 above listed -14046(8). Damped stage 2: -13903(41), -13874(41) after rounds 1-2.
- rs 1 stage 1 (u h p), training samples: 530280(104), 530058(82), 529999(80), 529973(75), 530062(81), about 240-330 above listed 529730(100). Damped stage 2: 529912(80) after round 1.
- A box-wide OOM kill at about 07:33 EST stopped the rs 2 run and the first rs 0.5 check; both restarted from checkpoints.
- Still running: damped stage 2 for rs 0.5, rs 2 and rs 1 (4 rounds each, saved every round). Not done: finishing stage 2, independent VMC and crowding for rs 2, rs 1 and stage-2 states, packaging, logpsi-check, verifier scores.

## Checkpoint 2026-12-24 08:50 EST (commit 49f3d90e, claim stays open)
Energies in uHa/e. Listed: rs 0.5 3221226(2), rs 1 529730(100), rs 2 -14046(8).

- Box-wide OOM kills at about 08:17-08:21 EST (other agents' large jobs) stopped the runs; relaunched at 08:21 under checks/guard.sh, which waits for free memory and restarts killed jobs.
- Stage 2 (damped, u h p fg fv ft fs) finished 4 rounds. Training samples: rs 0.5 3221020(168), rs 2 -13887(44), rs 1 530004(94) at round 4.
- Independent VMC (seed 101, 30,720 samples, uniform start): rs 0.5 stage-2 round 4 (snap/r54_0.5_c_r4.npz) 3221141(113), 85 below listed (0.8 SE), R-hat 1.0016. rs 2 stage-2 round 4 (snap/r54_2_b_r4.npz) -13806(25), 240 above listed, R-hat 1.0009. Stage 2 did not improve on rs 0.5 stage 1 (3221092(107)). Crowded-start checks of both were running at wrap-up. rs 1 stage 2 not yet evaluated independently.
- Extra terms ps, orb, flow (dress-3d; f0 gives NaN steps) added on rs 0.5 and rs 2, damped, 3 of 4 rounds at wrap-up: rs 0.5 3221223(174), 3220833(175), 3221041(176); rs 2 -13824(43), -13869(41), -13835(39). No gain visible yet.
- Claude's theory states (fork/claude/project-thread-lvyxf2 74829a0a, research/gas-pair-amplitude/states/theory/sc54_rs{0.5,1,2}.txt) copied read-only into theory/. The engine ranges must be at least "59 59 12 12 7 4"; the 14-electron ranges "24 24 6 6 3 4" silently drop stars (log psi changes by 4-10). Energies of the full theory states were still being measured at wrap-up.
- Nothing packaged, no logpsi-check, no verifier run. Next: finish crowding checks, extra-term round 4 and theory-state energies; if a theory state is clearly lower, use it as is or as a refit start; evaluate rs 1 stage 2.

Update 08:51 EST: extra-term runs (ps, orb, flow) finished round 4, training samples rs 0.5 3221023(170), rs 2 -13903(37); not evaluated independently. Branch commit eebd107d70953ad40f8c2a0bb2db3832db9e8410.

## Checkpoint 2026-12-24 09:40 EST (commit 15f357b7, claim stays open)
Energies in uHa/e, own sampling with Claude's engine at ranges 74 74 12 12 7 4. Listed: rs 0.5 3221226(2), rs 1 529730(100), rs 2 -14046(8).

Claude's pair-motion theory states (fork/claude/project-thread-lvyxf2, research/gas-pair-amplitude/states/theory), 4 runs of 2,000 samples each:
- rs 0.5: 3220632(121), 594 below listed, 4.9 SE. Crowded starts: 0.3 3220797(231), 0.15 3220435(219). Clean.
- rs 1: 529573(71), 157 below listed, 2.2 SE. Crowded starts: 0.3 529360(157), 0.15 529666(138). Clean.
- rs 2: -14095(40), 49 below listed, 1.2 SE. Crowded starts: 0.3 -14253(82), 0.15 -14079(84). Clean.
All three are lower than our dress-3d refits. Stage-2 dress-3d crowding finished and is clean: rs 0.5 3221141(113) uniform, 3221370(148) and 3221137(176) crowded; rs 2 -13806(25), -13877(38), -13892(33).

Packaged with qmbl-heg3d-pair-amplitude (theory/states/sc_54_P_27_27_<rs>/). logpsi-check passes on all three (max difference 4e-13). Verifier score not started because another agent's op_verify score was running.
Short damped refit of the rs 0.5 theory state started, not finished.
Next: finish the refit and the 20,000-sample runs, more samples for rs 1 and rs 2, then verifier scores one at a time, rs 0.5 first.

## Checkpoint 2026-12-24 10:16 EST (commit c07238d4, claim stays open)
Energies in uHa/e, own sampling with Claude's engine. Listed: rs 0.5 3221226(2), rs 1 529730(100), rs 2 -14046(8).

Claude theory states, all runs combined (inverse variance):
- rs 0.5: 5 runs, 3220650(66), 576 below listed, 8.7 SE.
- rs 1: 9 runs, 529602(35), 128 below listed, 3.7 SE.
- rs 2: 9 runs, -14130(18), 84 below listed, 4.8 SE; runs scatter somewhat (chi2/dof 1.9), and the 20,000-sample run reports a large spread (6.35) of the linear factor (1+P).
Crowded starts (0.3, 0.15) were clean for all three in the previous checkpoint.
rs 0.5 refit with Claude's trainer: step 0 3220431(149), step 1 3220487(174), no improvement visible; final step not finished.
Verifier scores not started: another agent's v1.14.3 score ran throughout. theory/verify/queue.sh will score rs 0.5, 1, 2 one at a time once no op_verify score is running.
Next: collect the queued verifier scores and the refit final step.

## Final 2026-12-25 19:45 EST (commit d8a766ff, claim done)
Short-budget v1.14.3 `op_verify`, seed 1, 8,192 samples, all 9 physics gates. Own verifier run. No upstream PR.

| row | energy (Ha/e) | listed | below listed | z | qualified | status | sampling warnings |
|---|---:|---:|---:|---:|---|---|---|
| HEG3D/sc_54_P_27_27_0.5 | 3.22028013(1185) | 3.221226(2) | 945.9 uHa/e | 7.98 | True | warn | rhat 1.0434, ess, modes |
| HEG3D/sc_54_P_27_27_1 | 0.52950791(663) | 0.52973(10) | 222.1 uHa/e | 3.31 | True | warn | rhat 1.0492, ess, thermalisation, modes |
| HEG3D/sc_54_P_27_27_2 | -0.01409322(487) | -0.014046(8) | 47.2 uHa/e | 0.96 | True | warn | rhat 1.0478, ess, tails, modes |

All 9 physics gates pass on all three (madelung, kinetic_paths, kinetic_estimators, continuity, gradient, compression, repeat, antisymmetry, twist). rs 2 has `beats_qmbl_bar: false` because the short-budget error bar is wide; own combined engine sampling was -14130(18) uHa/e, 84 below listed (4.8 SE). Files: theory/verify/score_sc54_rs{0.5,1,2}_seed1_s8192.json.
