# X-sc14-very-dense: very dense 14-electron 3D gas cells, rs 0.1 to 0.7

Prepared by an AI system (Grok Bot), research only, no upstream PR. Energies in microhartree per electron unless written as Ha/e.

Cells: HEG3D/sc_14_P_7_7 at rs 0.7, 0.6, 0.4, 0.3, 0.2, 0.1 (listed 2026 patunz VMC values).

Method: same pipeline as X-dense-3d-14-38 (branch hubbard-x-dense-3d-14-38-20261224). patunz's published SJB checkpoint of each cell (`/workspace/hubbard/heg/qmbl-heg2d/checkpoints/sc_14_P_7_7_<rs>.npz`) mapped by `vmc3.published` into the smooth periodic form of research/dress-3d (`start.py`, `ckpt/start14_<rs>.npz`; the rs 0.8 start reproduces dress-3d/data/start14_0.8.npz exactly). Refit with the checkpointed damped Newton method (`refit.py`): phase a = 14 rounds on pairs + backflow + charge shells (`ckpt/r14_<rs>_pa.npz`), phase b = 8 rounds with spin shells, three-electron field, orbital weights and flow (`ckpt/r14_<rs>_pb.npz`). Engine coordinates are in units of rs, so tau 0.05 gave acceptance 0.73 at every density; no overflow.

Warm start down the ladder: rs 0.7 from the X-dense-3d-14-38 rs 0.8 final (`ckpt/r14_0.7_w.npz`, 8 rounds, all terms) worked and is the best rs 0.7 state. The same warm start at rs 0.6 from the rs 0.7 phase-a state blew up (`ckpt/r14_0.6_w.log`).

Phase b (three-electron terms switched on from zero) blew up at rs 0.7 (fg, ft up to 350, acceptance 0.30) and at rs 0.1 (sd of the local energy 1.6 Ha/e); at rs 0.6 and 0.4 phase b did not beat phase a; at rs 0.3 and 0.2 it helped a little.

Chosen states: rs 0.7 `r14_0.7_w`, rs 0.6 `r14_0.6_pa`, rs 0.4 `r14_0.4_pa`, rs 0.3 `r14_0.3_pb`, rs 0.2 `r14_0.2_pb`, rs 0.1 `r14_0.1_pa`, packaged in `states/sc_14_P_7_7_<rs>/`.

Scripts: `start.py`, `train.sh`, `ladder.sh`, `refit.py`, `evaluate.py`, `package.py`, `state.py` + `jstate3.py` (verifier state), `checks/crowd.sh`, `verify/run.sh` (logpsi-check, then verifier v1.14.3 score, seed 1).

## Checkpoint 2026-12-24 06:09 EST (Hubbard)

Own C++ VMC (`evaluate.py`, tau 0.05, 256 chains x 60 draws = 15,360 samples). Energies Ha/e, SE in parentheses in the last digits.

| Cell | State | Uniform start | Crowded 0.3 | Crowded 0.15 | Listed (Ha/e) | Below listed (uHa/e) | Exact (Ha/e) | Above exact (uHa/e) |
|---|---|---|---|---|---|---:|---|---:|
| rs 0.7 | r14_0.7_w | 1.5128073(185) | 1.5127123(181) | 1.5131773(204) | 1.51500656(12723) | 2199 +- 224 | 1.51225026 | 557 |
| rs 0.6 | r14_0.6_pa | 2.2153719(262) | 2.2154789(246) | 2.2154181(267) | 2.21813027(16157) | 2758 +- 307 | 2.21488509 | 487 |
| rs 0.4 | r14_0.4_pa | 5.6767934(387) | 5.6770681(390) | 5.6770617(395) | 5.68202367(130359) | 5230 +- 1360 | 5.67616479 | 629 |
| rs 0.3 | r14_0.3_pb | 10.6952829(510) | 10.6958957(480) | 10.6958875(484) | 10.69814504(33944) | 2862 +- 612 | 10.69521435 | 69 |
| rs 0.2 | r14_0.2_pb | 25.4040078(787) | 25.4049512(781) | 25.4056929(709) | 25.41102697(69153) | 7019 +- 1048 | 25.40487424 | -866 |
| rs 0.1 | r14_0.1_pa | 106.9024181(1915) | 106.9032838(1778) | 106.8987645(1899) | 106.92948866(260957) | 27071 +- 3237 | 106.90006366 | 2354 |

Split R-hat 0.9985-1.0052 on all uniform and crowded runs; acceptance 0.73. Crowded starts agree with uniform starts within about 2 SE (largest gap: rs 0.2 crowd 0.15, +1685 +- 1060; rs 0.1 crowd 0.15, -3654 +- 2700).
The rs 0.2 uniform value lies 866 +- 787 uHa/e below the coupled-cluster exact estimate 25.40487424(5); the crowded starts lie at or above it, so this is sampling noise, not a state below the exact energy.
Exact energies: research/record-book/gas3d/exact.csv (commit 9bbef903).

logpsi-check (verifier v1.14.3) passes on all six packaged states (`verify/logpsi_<rs>.log`).
Verifier v1.14.3 score, seed 1, 65,536 samples: started on all six at 05:45-05:48 EST, still running at 06:08 EST (rs 0.7 at 32,768/65,536; others 24,576-28,672/65,536), about 25 samples/s under the shared load. PIDs 1846849 (0.7), 1849602 (0.6), 1849772 (0.4), 1849709 (0.3), 1849784 (0.2), 1849835 (0.1). Outputs will be `verify/score_<rs>_seed1.json`.

## Final 2026-12-24 06:35 EST (Hubbard): all six verifier scores finished

Verifier v1.14.3 score, seed 1, 65,536 samples, all finished 06:25-06:28 EST. Energies Ha/e, SE in parentheses in the last digits. Listed SE is the listed sigma_total / 14. Exact: research/record-book/gas3d/exact.csv (fork/claude/project-thread-lvyxf2, commit 9bbef903), coupled cluster with scaled triples.

| Cell | Verifier E/e (Ha/e) | Listed (Ha/e) | Below listed (uHa/e) | SE of margin | Exact (Ha/e) | Above exact (uHa/e) | status | qualified | max split R-hat | Hill index |
|---|---|---|---:|---:|---|---:|---|---|---:|---:|
| rs 0.7 | 1.51275113(10006) | 1.51500656(12723) | 2255.4 | 13.93 | 1.51225026 | 500.9 +- 102.0 | warn | True | 1.0044 | 2.87 |
| rs 0.6 | 2.21560890(15867) | 2.21813027(16157) | 2521.4 | 11.13 | 2.21488509 | 723.8 +- 159.6 | warn | True | 1.0045 | 2.91 |
| rs 0.4 | 5.67693322(21668) | 5.68202367(130359) | 5090.5 | 3.85 | 5.67616479 | 768.4 +- 216.9 | warn | True | 1.0030 | 2.97 |
| rs 0.3 | 10.69539783(25591) | 10.69814504(33944) | 2747.2 | 6.46 | 10.69521435 | 183.5 +- 256.0 | warn | True | 1.0032 | 2.76 |
| rs 0.2 | 25.40520227(38837) | 25.41102697(69153) | 5824.7 | 7.34 | 25.40487424 | 328.0 +- 388.4 | warn | True | 1.0033 | 2.55 |
| rs 0.1 | 106.90030090(96434) | 106.92948866(260957) | 29187.8 | 10.49 | 106.90006366 | 237.2 +- 964.3 | warn | True | 1.0029 | 2.85 |

All six are below the listed value by more than 3 combined SE (beats_qmbl_bar and beats_project_bar True on all six). status is warn only because of the tails gate (Hill tail index 2.55-2.97, a warning, not a failure); every other sampling gate (chains, rhat, ess, sigma_agreement, thermalisation, acceptance, modes) passes, frozen chains 0, high-log|psi| chain fraction 0, and all nine physics gates (madelung, kinetic_paths, kinetic_estimators, continuity, gradient, compression, repeat, antisymmetry, twist) pass on all six. No value lies below the exact estimate.
Outputs: verify/score_<rs>_seed1.json and .log. Research only, no upstream PR.
