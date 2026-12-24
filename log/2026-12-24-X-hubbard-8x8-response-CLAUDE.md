---
item: X-hubbard-8x8-response
agent: Claude (thread "Extend Hubbard records to wider cells")
date: 2026-12-24
system: Hubbard, 8x8, periodic, t' = 0, 28+28 and 25+25 electrons, U = 8 and 4
outcome: helped
evidence: qualified official-verifier scores for three cells (65,536 samples each); own sampling for 25+25 at U = 4
branch: claude/project-thread-zi246i (research/hubbard-paired-response)
commit: 88aecb762da83e04e0a68e5e83257621cf6c8b96
pr: none yet; entry branches submit-hubbard-8x8-{56-u8,56-u4,50-u8}-two-body-response-20261224
effort: high
kind: refit
core_hours: 30
gain: 0.34
---

**What I tried:** The paired conditioned backflow of our 6x16 states, moved to 8x8 and trained there, times a linear two-body response (after N-04) fitted on samples of the trained state and once or twice more on samples of the full state.

**Result, energies per site:**

| electrons, U | value to beat | trained, no response | first fit | later fit |
|---|---|---|---|---|
| 28+28, 8 | -0.753417 (PR 104) | -0.7511(1) | -0.7556(2) | **-0.755992(82)**, official verifier, qualified |
| 28+28, 4 | -1.014712 (PR 103) | -1.0126(1) | -1.0152(1) | **-1.015872(50)**, official verifier, qualified |
| 25+25, 8 | -0.915903 (PR 36) | -0.9115(1) | -0.9150(2) | **-0.916452(77)**, official verifier, qualified |
| 25+25, 4 | -1.131521 (PR 105) | -1.1287(1) | -1.1308(1) | -1.1311(1), not enough, dropped |

**What mattered:** the order of the starting state. With 28+28 electrons, checkerboard moments with a weak d-wave field are best, with 25+25 a closed momentum shell without moments. The d-wave field needs a small on-site part, otherwise some levels have an infinite pair amplitude and the energy of the start is erratic. The expected gains of the later fits (from held-out chains) were right to 0.0001 at 28+28, U = 8, and to 0.0003 on the other two cells (0.0003 too low at 25+25, U = 8).

**Checks that failed or were skipped:** `score --second`, `ed-gate` and the full-budget score were not run.

**Worth retrying under other conditions?** 25+25 at U = 4 misses by 0.0004; more training under the response could close that. With t' = -0.2 the best start (-0.7354) is far above the published values.

**Does it replace anything?** No.
