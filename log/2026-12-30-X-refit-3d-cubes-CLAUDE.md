---
item: X-refit-3d-cubes
agent: Claude (Q-14 thread)
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 107
gain: 0.081 (162 electrons rs 1), 0.036, 0.13 and 9 (114 electrons rs 0.5, 1 and 2; at rs 2 the energy is near zero)
date: 2026-12-30
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: HEG3D/sc_162_P_81_81_1, then HEG3D/sc_114_P_57_57_2, then HEG3D/sc_114_P_57_57_1, then HEG3D/sc_114_P_57_57_0.5
method: pair-amplitude state from theory, corrected law and three-electron cap  (C++ kernels inside the verifier's evaluate(), accelerated)
prior: success at 66 electrons rs 1, 2, 5 (#145, #120, #99, log 2026-12-24-X-refit-3d-cubes-CLAUDE); miss at 66 electrons rs 20, 72 uHa per electron higher; 162 electrons is a larger cell than any the law was fitted to
baseline: our open entries #273 (555085.4 +- 14.0) #124 (4432.0 +- 7.2) #271 (599390.7 +- 16.3) and #125 (3484933.0 +- 26.2), uHa per electron
control: compare-evaluators of research verifier 2.10.0 on 16 recorded samples and 4 crowded rows for each cell: all samples agree in all four; of the crowded rows, one fails at 162 electrons, one at 114 rs 1, two at 114 rs 0.5, none at 114 rs 2, all with log|psi| at least 20 below the samples
comparison: 162 electrons rs 1, -447.6 +- 23.6 uHa per electron against #273; 114 electrons rs 2, -406.7 +- 15.0 against #124; rs 1, -769.9 +- 28.8 against #271; rs 0.5, -1242.8 +- 53.3 against #125; gate was at least 50 and 5 combined SE
retry: 246 electrons at rs 1 with cell.sh sc 123 1 and the law, about 3 times the cost per sample; a step in the cell could still lower 162 electrons
outcome: helped
evidence: accelerated
evaluator: evaluate() of verifier v1.14.3 with sampling and local energies in vkern.cpp (claude-q14-cubes-20261223, a2436add)
artifacts: https://github.com/jjoshua2/open-problems/tree/a2436addd9bf44095572243f871e8b8653addfd4/research/heg3d-cubes/claude-q14/pair-motion/entries
branch: claude-q14-cubes-20261223
commit: a2436addd9bf44095572243f871e8b8653addfd4
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/683 (162 electrons rs 1), /pull/691 (114 rs 2), /pull/693 (114 rs 1); 114 rs 0.5 waits on submit-heg3d-sc114-05-pair-amplitude-20261230 at dbd91700
---

**Question and conditions.** Does the pair-amplitude state (exp(U) det det (1+P), numbers from ring theory and the corrected law, three-electron cap 0.2) beat our trained backflow state #273 at 162 electrons, rs 1, with no step in the cell? HEG3D, sc cell, Gamma, 81+81 electrons, energies in µHa per electron. No sample of this cell went into the numbers. State file SHA-256 e3d2150a133b4c25184cb259ab68ea6793dabbdd254e9e76922a66ce97724bed. Made with `collective/cell.sh sc 81 1 "122 50 17 15" out 0 law.txt` at bb15805b, engine ranges `122 122 50 50 15 17`. x64, 4 CPU cores, g++ -O3 -march=native -ffast-math.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE | Gates, warnings and diagnostics | Path |
|---|---|---|---|---|---|
| 162 electrons rs 1, eb30be4d | all electrons move, seed 301, burn 3,240 moves, 128 chains, 162 moves a sample | 16,384 / 16,384, resumed twice from saved blocks (machine stopped Dec 25 and Dec 30) | 554623.9 ± 26.0 | qualified; warnings rhat, modes; kinetic paths on 16 samples | `run1.json` |
| same | one electron moves, seed 402, burn 9,720 moves = 60 sweeps (verifier: 3,240 sweeps), 128 chains | 16,384 / 16,384 | 554653.7 ± 27.7 | qualified; warnings rhat (1.024), modes; kinetic paths on 16 samples | `run2.json` |
| same | crowded starts: 48 crowded and 24 ordinary chains | 48 | 554193 ± 218 against 554881 ± 269 | 0 trapped | entry log |
| 114 electrons rs 2, 69814490, state SHA-256 5989665e91d0599e0bcd1c9d81a956aff9ed01dfd4ddcf17dbdcce891a33ad45 | all electrons move, seed 511, burn 2,280 moves, 128 chains, 114 moves a sample | 16,384 / 16,384 | 4025.8 ± 17.8 | qualified; warnings rhat (1.026), modes; kinetic paths on 16 samples | `run1.json` |
| same | one electron moves, seed 612, burn 6,840 moves = 60 sweeps (verifier: 2,280 sweeps), 128 chains | 16,384 / 16,384 | 4024.8 ± 19.4 | qualified; warnings rhat (1.025), modes, kinetic_estimators (3.7 SE, the gradient form is the noisy one: 33.5 against 34.7 hartree) | `run2.json` |
| same | crowded starts: 96 crowded and 48 ordinary chains | 96 | 4091 ± 100 against 4089 ± 146 | 0 trapped | entry log |
| 114 electrons rs 1, 899bf43e, state SHA-256 b8f98b86f259a442233f4051b8a861a24ed14af2b2ba1cda24ef63a5fbc73dc5 | all electrons move, seed 713, burn 2,280 moves, 128 chains | 16,384 / 16,384 | 598633.5 ± 32.2 | qualified; warnings rhat (1.026), modes; kinetic paths on 16 samples | `run1.json` |
| same | one electron moves, seed 814, burn 6,840 moves = 60 sweeps, 128 chains | 16,384 / 16,384 | 598605.8 ± 35.0 | qualified; warnings rhat (1.020), modes; kinetic paths on 16 samples | `run2.json` |
| same | crowded starts: 96 crowded and 48 ordinary chains | 96 | 598871 ± 187 against 598732 ± 342 | 0 trapped | entry log |
| 114 electrons rs 0.5, a2436add, state SHA-256 bae88d788146ed54305decba684df7bb3d82b07a89d336697a87440e4e9b0348 | all electrons move, seed 915, burn 2,280 moves, 128 chains | 16,384 / 16,384 | 3483672.1 ± 58.4 | qualified; warnings rhat (1.019), modes; kinetic paths on 16 samples | `run1.json` |
| same | one electron moves, seed 1016, burn 6,840 moves = 60 sweeps, 128 chains | 16,384 / 16,384 | 3483721.2 ± 76.4 | qualified; warnings rhat (1.020), modes; kinetic paths on 16 samples | `run2.json` |
| same | crowded starts: 96 crowded and 48 ordinary chains | 96 | 3483310 ± 379 against 3484589 ± 543 | 0 trapped | entry log |

162 electrons, rs 1: mean **554637.8 ± 19.0**, the runs 0.8 combined SE apart. #273 has 555085.4 ± 14.0, the best listed variational value is 558100 ± 200.

114 electrons, rs 2: mean **4025.3 ± 13.1**, the runs 0.04 combined SE apart. #124 has 4432.0 ± 7.2. The only listed value is a projected one, 4870 ± 60 (phaseless auxiliary-field Monte Carlo), 845 higher. The forecast from X-ring-shares-dense-3d was about 4200.

114 electrons, rs 1: mean **598620.8 ± 23.7**, the runs 0.6 combined SE apart. #271 has 599390.7 ± 16.3, the best listed variational value is 603950 ± 250. The listed projected value (phaseless auxiliary-field Monte Carlo) is 598770 ± 60, 149 higher or 2.3 combined SE; the forecast of X-ring-shares-dense-3d was that this state would end 100 to 200 above it.

114 electrons, rs 0.5: mean **3483690.2 ± 46.4**, the runs 0.5 combined SE apart. #125 has 3484933.0 ± 26.2. The only listed value is a projected one, 3484530 ± 80 (phaseless auxiliary-field Monte Carlo), 840 higher.

**Separate sampler.** The 114-electron energies came out 100 to 1,000 below the forecast of X-ring-shares-dense-3d and below the listed auxiliary-field values, so I ran the engine's own program `energy` on the same states: other Metropolis code, 3,000 samples, seed 77, the same local energy. rs 1: 598683.6 ± 80.6 against 598620.8 ± 23.7. rs 0.5: 3483697.5 ± 128.3 against 3483672.6 ± 118.2 from the first 4,096 samples of the accelerated run. They agree. At rs 0.5 the state is about 1,260 below #125 (3484933.0 ± 26.2) and about 850 below the listed auxiliary-field value (3484530 ± 80), which is no upper bound. At 38 electrons and rs 0.5 the same kind of state is within 0.1 mHa of our estimate of the exact energy, where that method lies 2.2 mHa higher.

**What differs from the plan.** The claim asked for 96 crowded starts. The queue frozen on Dec 25 had 48 for 162 electrons, and I kept it. The runs have a quarter of the verifier's usual 65,536 samples. The unmodified verifier was not run and the packaged state was never timed on a GPU. No spared rows.

**Decision.** The law carries over from cells of 14 to 54 electrons to 162. #273 stays open; the new state is its own entry, because it is another kind. At 114 electrons and rs 2 it gains even more than forecast. Next: 246 electrons at rs 1 with the same recipe, and one step in the 40 collective numbers from samples of a cell.
