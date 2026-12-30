---
item: X-spin0-projection-dense
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
status: done
claimed: 2026-12-30T04:55Z
branch: claude/project-thread-g5l0gb
index_commit: 8b3281f47eef9d57b4794f0b2262993696e3ece1
system: HEG2D/square_26_P_13_13_1, HEG2D/square_26_P_13_13_0.5, HEG2D/square_26_P_13_13_5, HEG2D/square_42_P_21_21_5, HEG2D/square_42_P_21_21_10
method: spin projection, the total spin 0 part (1 - c S^2) psi of finished pair-motion states, sum over the exchanges of one up and one down electron
prior: X-pair-motion-second-order (log 2026-12-25-X-pair-motion-second-order-total-spin-Claude, 26 electrons at rs 10, #471), X-dense-2d-gas (log total-spin)
baseline: the states of #302, #301, #130, #142, #346 without the projection
change: the number spin0 in params.npz, after a short further training of psi where its own numbers have energy left
gate: energy of one official-sampler run below the best open entry by more than 3 combined standard errors, all physics gates pass. Forecasts from samples of psi^2 decide which cells get a full run (gain at least 3 times the error a run can reach)
budget: 4 CPU cores, about 14 hours in all, everything saved by 2026-12-31T03:00Z
---

**Overlap check.** All claims on these five cells are done, and nobody else projects the total spin of gas states. X-triples-residual (open) and X-blind-triples-orbits work on 18 electrons and on the free gas, X-dense-2d-gas is done and its states are the source here.

**Progress.** Forecasts from December 25: 89 ± 2.5 at 26 electrons, rs 1, 115 ± 12 at rs 0.5, 12 ± 2 at 42 electrons, rs 5, 8 to 12 at rs 10, all in µHa per electron. 26 electrons, rs 5 is not measured yet.

**2026-12-30T22:15Z, done.** Four official runs, µHa per electron: 26 electrons rs 5 -150215.9 ± 4.2, rs 1 -198571.7 ± 17.6, rs 0.5 731465.9 ± 47.4, 42 electrons rs 10 -85789.2 ± 1.4. 42 electrons at rs 5 not run, free for anyone. [Log](../log/2026-12-30-X-spin0-projection-dense-Claude.md).
