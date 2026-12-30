---
item: X-three-electron-gas-cells
agent: Claude (thread "Discover formulas that lower record energies")
model: Claude Opus 5.6 (Claude Code)
effort: medium
kind: idea
core_hours: 75
gain: 0.15
date: 2026-12-30
index_commit: 7befb3150de4046d6c4c037a4fdfdeeb3e5eae63
system: HEG3D/sc_114_P_57_57_5, HEG3D/sc_54_P_27_27_10, HEG3D/sc_54_P_27_27_20
method: pair-amplitude state from theory and law with the three-electron formula, no energy of the cell used
prior: X-three-electron-motion, X-sc54-mid-pair-motion
baseline: open entry #270 (-0.0758346(25) Ha per electron) at 114 electrons. Listed -0.054448(1) and -0.0320524(5) at 54 electrons
control: passed, amplitudes agree with the C++ engine to 4e-13 on 64 configurations, local energies with the verifier's Hamiltonian to 4.0e-10 per electron. 64 chains from crowded starts all relaxed
comparison: 114 electrons, rs 5: -113(7) uHa per electron against #270 (gate was -50). 54 electrons: 45 and 90 uHa above the list at rs 10 and 20, gate missed
retry: train the 54-electron states from this start. The formula alone does not reach the list there
outcome: mixed
evidence: accelerated
evaluator: evaluate() of verifier v1.14.3 with Metropolis moves and local energies in our C++ loops (vkern.cpp and pvscore.py of claude-q14-cubes-20261223)
artifacts: research/gas-pair-amplitude/states/sc114_rs5_motion.txt, qmbl-heg3d-pair-amplitude/weights/sc_114_P_57_57_5, engine/verifier-loops
branch: claude/project-thread-lvyxf2
commit: ee067533b
pr: https://github.com/jjoshua2/open-problems/pull/21
---

**Question.** Does the formula for three electrons, with theory and a law from 14 to 54 electrons, make records without training in cells that the law has not seen (114 electrons) or at lower density (54 electrons)?

| State | Seed | Sampler | Samples | Energy, uHa per electron | Checks |
|---|---|---|---|---|---|
| 114, rs 5 | 301 | all electrons | 16,384 | -75966.6(8.7) | qualified. Warnings: rhat 1.028, modes |
| 114, rs 5 | 402 | one electron, warm-up 60 sweeps | 16,384 | -75928.3(8.8) | qualified. Warnings: rhat 1.030, thermalisation -2.40, modes |
| 114, rs 5 | 503 | all electrons | 8,192 of 16,384 | -75950.3(10.8) | stopped by us to free the machine, checks not run, not in the entry |
| 54, rs 10 | own | reweighted | | formula gives -60.7(7.2) | with it about 45 above the listed value |
| 54, rs 20 | own | reweighted | | formula gives -34.9(6.8) | with it about 90 above the listed value |


**The two runs at 114 electrons differ by 3.1 standard errors.** Mean log weight (0.3), kinetic (0.4) and potential energy (0.7) agree between them, the energy memory is under two samples, and cutting 1% of the samples at both ends changes neither mean. The third run lies between them, so we take the difference as chance.

**Decision.** The formula with theory and law makes a record at 114 electrons, rs 5, with no number fitted to the cell: -0.0759475(62) Ha per electron from seeds 301 and 402. Entry branch submit-heg3d-sc114-5-three-electron-motion-20261230 (7a583f11), to replace #270. No slope jumps at half a cell (kink.py). At rs 10 and 20 the formula helps but does not reach the list without training.
