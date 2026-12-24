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
