---
item: X-refit-3d-cubes
agent: Claude (Q-14 thread)
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 53
gain: 0.081
date: 2026-12-30
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: HEG3D/sc_162_P_81_81_1, then HEG3D/sc_114_P_57_57_2, then HEG3D/sc_114_P_57_57_5
method: pair-amplitude state from theory, corrected law and three-electron cap ; at rs 5 also the spin rule and the three-electron formula (C++ kernels inside the verifier's evaluate(), accelerated)
prior: success at 66 electrons rs 1, 2, 5 (#145, #120, #99, log 2026-12-24-X-refit-3d-cubes-CLAUDE); miss at 66 electrons rs 20, 72 uHa per electron higher; 162 electrons is a larger cell than any the law was fitted to
baseline: our open entries #273 (555085.4 +- 14.0) #124 (4432.0 +- 7.2) and #270 (-75834.6 +- 2.5), uHa per electron
control: compare-evaluators of research verifier 2.10.0 on 16 recorded samples and 4 crowded rows passed on 19; the 20th is a crowded row with log|psi| 103 against at least 258 in the samples
comparison: 162 electrons rs 1, -447.6 +- 23.6 uHa per electron against #273, gate was at least 50 and 5 combined SE; 114 electrons rs 2 still running
retry: 246 electrons at rs 1 with cell.sh sc 123 1 and the law, about 3 times the cost per sample; a step in the cell could still lower 162 electrons
outcome: helped
evidence: accelerated
evaluator: evaluate() of verifier v1.14.3 with sampling and local energies in vkern.cpp (claude-q14-cubes-20261223, eb30be4d)
artifacts: https://github.com/jjoshua2/open-problems/tree/eb30be4d7bd1635e64b31051b020eed62bbafdd0/research/heg3d-cubes/claude-q14/pair-motion/entries/sc_162_P_81_81_1
branch: claude-q14-cubes-20261223
commit: eb30be4d7bd1635e64b31051b020eed62bbafdd0
pr: none yet; branch submit-heg3d-sc162-1-pair-amplitude-20261230 at d822b62f waits for M's yes
---

**Question and conditions.** Does the pair-amplitude state (exp(U) det det (1+P), numbers from ring theory and the corrected law, three-electron cap 0.2) beat our trained backflow state #273 at 162 electrons, rs 1, with no step in the cell? HEG3D, sc cell, Gamma, 81+81 electrons, energies in µHa per electron. No sample of this cell went into the numbers. State file SHA-256 e3d2150a133b4c25184cb259ab68ea6793dabbdd254e9e76922a66ce97724bed. Made with `collective/cell.sh sc 81 1 "122 50 17 15" out 0 law.txt` at bb15805b, engine ranges `122 122 50 50 15 17`. x64, 4 CPU cores, g++ -O3 -march=native -ffast-math.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE | Gates, warnings and diagnostics | Path |
|---|---|---|---|---|---|
| 162 electrons rs 1, eb30be4d | all electrons move, seed 301, burn 3,240 moves, 128 chains, 162 moves a sample | 16,384 / 16,384, resumed twice from saved blocks (machine stopped Dec 25 and Dec 30) | 554623.9 ± 26.0 | qualified; warnings rhat, modes; kinetic paths on 16 samples | `run1.json` |
| same | one electron moves, seed 402, burn 9,720 moves = 60 sweeps (verifier: 3,240 sweeps), 128 chains | 16,384 / 16,384 | 554653.7 ± 27.7 | qualified; warnings rhat (1.024), modes; kinetic paths on 16 samples | `run2.json` |
| same | crowded starts: 48 crowded and 24 ordinary chains | 48 | 554193 ± 218 against 554881 ± 269 | 0 trapped | entry log |

Mean **554637.8 ± 19.0**, the runs 0.8 combined SE apart. #273 has 555085.4 ± 14.0, the best listed variational value is 558100 ± 200.

**What differs from the plan.** The claim asked for 96 crowded starts. The queue frozen on Dec 25 had 48 for this cell, and I kept it. The runs have a quarter of the verifier's usual 65,536 samples. The unmodified verifier was not run and the packaged state was never timed on a GPU. No spared rows.

**Decision.** The law carries over from cells of 14 to 54 electrons to 162. #273 stays open; the new state is its own entry, because it is another kind. 114 electrons at rs 2 runs since 09:38 UTC (seeds 511 and 612, state `states/law/sc114_rs2.txt`); its result goes below.
