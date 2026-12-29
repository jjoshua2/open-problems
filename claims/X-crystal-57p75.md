---
item: X-crystal-57p75
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
status: done
claimed: 2026-12-29T20:23Z
branch: claude-heg2d-refits-20261223
index_commit: f4ca4c4f5e5c8f80c46367f157e21ca89c1c5856
system: HEG2D/square_57_P_57_0_75
method: floating crystal of 56 sites and one running electron, three stages of backflow, carried from 69 electrons at rs 75
prior: X-floating-crystal-2d (E-428), audit/heg113 (QMBL #656), X-refit-57p75-muse (#177)
baseline: open entry #177, -13471.52 +- 0.15 uHa per electron, and states/HEG2D/square_69_P_69_0_75 at open-problems b51bd649
change: retrain the lost 57-electron state with the repaired float build and the bounded pair function at zero distance
gate: own sampling at least 10 uHa per electron below #177 with matching kinetic estimates from uniform starts, then one accelerated run with each of the verifier's samplers
budget: CPU beside the 113-electron run at rs 40, stop before 2026-12-30T21:00Z, pause at 23:00Z
---

**Overlap check.** X-floating-crystal-2d trained this cell on December 25 (-13490.6 +- 0.2, own sampling) and released it without weights. Codex entered 113 electrons as #656. No open claim or entry has a crystal at 57 electrons.

**Progress.** Done, 2026-12-29T22:45Z: -13490.65 +- 0.06 from two accelerated runs, 19 below #177 (log/2026-12-29-X-crystal-57p75-CLAUDE.md). Entry text and branch are ready, nothing is running.
