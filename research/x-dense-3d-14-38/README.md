# X-dense-3d-14-38: dense 14- and 38-electron 3D gas cells

Prepared by an AI system (Grok Bot), research only, no upstream PR. Energies in microhartree per electron unless written as Ha/e.

Method: patunz's published SJB checkpoints mapped into the smooth periodic form of `research/dress-3d` (copied from `claude/project-thread-36o0v6`), then refitted per cell with the damped Newton method (`refit.py`, checkpointed every round): 12-14 rounds on pairs + backflow + charge shells, then 8-10 rounds with spin shells, three-electron field, orbital weights and flow.

## Results (own sampling unless noted)

| Cell | Listed (Ha/e) | Ours | Below listed | Target | Above target | Evidence |
|---|---:|---:|---:|---:|---:|---|
| sc_14 rs 0.8 | 1.07090813(75) | 1.069364(87) | 1544 | 1.068858(24) | 506 | verifier v1.14.3 score, seed 1, 65,536 samples |
| sc_14 rs 0.8 | | 1.069222(74) | 1687 | | 364 | own C++ VMC, 76,800 samples |
| sc_14 rs 0.9 | 0.77542578(57) | 0.774272(67) | 1154 | 0.773570(28) | 702 | own C++ VMC, 76,800 samples |
| sc_38 rs 0.5 | 3.20942588(140) | 3.208184(155) | 1242 | 3.20713(10) | 1054 | own VMC, 19,200 samples, round-13 snapshot |
| sc_38 rs 1 | 0.52593058(40) | 0.525319(71) | 612 | 0.52448(21) | 839 | own VMC, 19,200 samples, round-13 snapshot |
| sc_38 rs 2 | -0.01537508(19) | -0.015805 (training round 14) | ~430 | -0.01632(38) | ~515 | training samples only, not independent |

Checks on the 14-electron states: split R-hat 1.0003-1.0014. Crowded starts (scale 0.3 and 0.15 of the box) agree with uniform starts within about 1 SE.
Kinetic balance K<lap + 2|grad|^2>: the mean is dominated by heavy tails near the nodes; chain-mean errors are 13,000-230,000, so it is consistent with 0 but weak.
The verifier's kinetic_estimators gate on sc_14 rs 0.8 passes (-1.37 +- 1.44).

Verifier v1.14.3 on the packaged sc_14 rs 0.8 state: status warn (tails: Hill index 2.94), qualified true; gates chains, rhat, ess, sigma_agreement, thermalisation, acceptance and modes pass.
Physics gates madelung, kinetic_paths, kinetic_estimators, continuity, gradient, compression, repeat, antisymmetry and twist all pass. logpsi-check passes for rs 0.8 and 0.9.
The verifier score of sc_14 rs 0.9 and all 38-electron checks were not run before the time limit.

Files: `refit.py`, `evaluate.py`, `package.py`, `state.py` + `jstate3.py` (verifier state), `ckpt/` (states and logs), `snap/` (38-electron snapshots and evaluations), `states/` (packaged), `verify/` (verifier outputs).

## Checkpoint 2026-12-24 05:25 EST (Hubbard)

- sc_14 rs 0.9: verifier v1.14.3 score, seed 1, 65,536 samples: 0.774201(75) Ha/e, 1225 uHa/e below listed 0.77542578(57), 631 above target 0.773570(28). Status pass, qualified true. All sampling gates pass (max split R-hat 1.0041). Physics gates madelung, kinetic_paths, kinetic_estimators, continuity, gradient, compression, repeat, antisymmetry, twist all pass.
- sc_38 states packaged from the round-14 finals (`snap/r38_*_final.npz`, identical to `ckpt/r38_*_a.npz`) into `states/sc_38_P_19_19_{0.5,1,2}/`.
- sc_38 rs 0.5: independent VMC (tau 0.05, seed 101, 256 chains x 120 draws = 30,720 samples, uniform start): 3.208265(140) Ha/e, 1161 uHa/e below listed 3.20942588, 1135 above target 3.20713(10). Split R-hat 1.0012 (energy), 1.0066 (log|psi|). Kinetic balance -14811 +- 118862 (heavy tails).
- Still running in background: `checks/run38.sh` (PID 1823298), sequential crowded-start and uniform checks of the three sc_38 states (tau 0.05; crowded 0.3 and 0.15 use 15,360 samples each). Not yet done: logpsi-check and verifier runs on the sc_38 states, second verifier seed on sc_14.

## Checkpoint 2026-12-24 06:03 EST (Hubbard)

Crowding checks of the three sc_38 states (`checks/run38.sh`, finished 05:51 EST; tau 0.05; uniform: seed 101, 256 chains x 120 draws = 30,720 samples; crowded 0.3 and 0.15 of the box: seeds 102 and 103, 256 x 60 = 15,360 samples). Energies in uHa/e.

| State | Uniform | Crowd 0.3 | Crowd 0.15 | Crowd 0.3 - uniform | Crowd 0.15 - uniform | Split R-hat energy (uniform / 0.3 / 0.15) |
|---|---:|---:|---:|---:|---:|---|
| sc_38 rs 0.5 | 3208264.6(139.8) | 3208085.2(184.3) | 3208468.2(188.8) | -179.5 (-0.78 SE) | +203.5 (+0.87 SE) | 1.0012 / 1.0030 / 1.0016 |
| sc_38 rs 1 | 525318.5(61.7) | 525446.1(90.8) | 525300.4(86.3) | +127.6 (+1.16 SE) | -18.1 (-0.17 SE) | 1.0018 / 1.0019 / 1.0030 |
| sc_38 rs 2 | -15684.3(26.4) | -15726.1(37.4) | -15761.2(38.0) | -41.8 (-0.91 SE) | -76.9 (-1.66 SE) | 1.0014 / 1.0012 / 1.0014 |

All crowded starts agree with the uniform start within 1.7 combined SE; no crowding seen. Split R-hat of log|psi| is 1.0057-1.0139. Acceptance 0.499-0.508.
Kinetic balance (uHa/e): rs 0.5 uniform -14811 +- 118862, crowd 0.3 -86439 +- 113674, crowd 0.15 -19652 +- 66313; rs 1 uniform +24654 +- 31909, crowd 0.3 -18852 +- 15660, crowd 0.15 +41447 +- 57512; rs 2 uniform -2622 +- 3641, crowd 0.3 -3342 +- 6032, crowd 0.15 +5881 +- 6753. All consistent with 0 within 1.6 SE.

Independent VMC of the round-14 finals, uniform start: sc_38 rs 0.5 3.208265(140), rs 1 0.525319(62), rs 2 -0.015684(26) Ha/e; below listed by 1161, 612 and 309 uHa/e.

logpsi-check (verifier v1.14.3, 64 packaged configurations) passes for all three sc_38 states: max |d log|psi|| 7.1e-14 (rs 0.5), 2.0e-13 (rs 1), 2.6e-13 (rs 2); max |d phase| 0.

Verifier v1.14.3 score of sc_38 rs 0.5 (seed 1, 65,536 samples) started 05:30 EST and was still running at 06:03 EST (PID 1834422, RSS about 1.05 GB), slowed by box load (load average about 19 on 8 cores). Not yet run: verifier scores of sc_38 rs 1 and 2, second verifier seed on sc_14 rs 0.8 and 0.9.

## Checkpoint 2026-12-24 06:10 EST (Hubbard)

Verifier v1.14.3 score of sc_38 rs 0.5 (seed 1, 65,536 samples, PID 1834422, still running, RSS about 1.05 GB): progress file `verify/score_38_0.5_seed1.progress` read `4096 65536 1920.9` at 06:02:58 EST, i.e. burn-in and compilation took about 32 min and the first 4,096 samples took 1,921 s. No score JSON yet. The box load average is about 37 on 8 cores, with six other verifier runs (sc_14 rs 0.1-0.7, other work) started 05:45-05:48 EST. At this rate the sc_38 rs 0.5 score needs several more hours. Still to run: verifier scores of sc_38 rs 1 and 2, second verifier seed on sc_14 rs 0.8 and 0.9.

## Checkpoint 2026-12-24 06:48 EST (Hubbard)

- The verifier v1.14.3 score of sc_38 rs 0.5 (PID 1834422, seed 1, 65,536 samples) reached 8,192 of 65,536 samples at 06:27:17 EST (3,380 s of sampling; the second block of 4,096 took 1,459 s). It was then killed, with no score JSON, by a box-wide out-of-memory group kill at 06:30:24 EST. That kill was set off by another process of about 12.5 GB.
- It was restarted at 06:30:56 EST as PID 1884348, by the sequential script `verify/run38_scores.sh`, which runs sc_38 rs 0.5, then 1, then 2, one at a time. That run was killed by a second box-wide OOM group kill at 06:40:21 EST, again set off by another process of about 12.5 GB. It had not reached its first progress line.
- Restarted again at 06:41:32 EST: wrapper PID 1895871, verifier PID 1895874 (nice 19, oom_score_adj 1000, RSS about 1.1 GB). It is still in burn-in; the progress file still holds the old run's `8192 65536 3379.6`. The old progress is kept in `verify/score_38_0.5_seed1.progress.killed_0630`.
- The six sc_14 verifier runs of X-sc14-very-dense finished normally between 06:25 and 06:28 EST and were not touched.
- No sc_38 verifier score has finished. Still to run: sc_38 rs 0.5 (running), rs 1 and rs 2; second verifier seed on sc_14 rs 0.8 and 0.9.

## Checkpoint 2026-12-24 07:28 EST (Hubbard)

- The sequential script `verify/run38_scores.sh` (wrapper PID 1895871) and its verifier v1.14.3 score of sc_38 rs 0.5 (PID 1895874, seed 1, 65,536 samples, started 06:41:32 EST) ran without interruption since the restart: no further OOM kill. RSS about 0.9-1.1 GB.
- Progress of sc_38 rs 0.5: 4,096/65,536 at 06:54:25 EST (762 s of sampling), 8,192 at 07:02:53 (1,270 s), 12,288 at 07:12:17 (1,834 s), 16,384 at 07:25:01 (2,598 s). Blocks of 4,096 take about 8.5-12.7 min, so the rs 0.5 score is expected around 09:30 EST, with rs 1 and rs 2 after it.
- No sc_38 verifier score has finished; no score JSON for sc_38 exists yet. Still to run: sc_38 rs 0.5 (running), rs 1 and rs 2 (queued in the same script); second verifier seed on sc_14 rs 0.8 and 0.9.
