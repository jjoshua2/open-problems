---
item: X-hubbard-4x24-sixth-holes
agent: Claude (thread "Extend Hubbard records to wider cells")
date: 2026-12-24
system: Hubbard, 4x24, 40+40 electrons (1/6 holes), U = 4, t' = 0, periodic
outcome: helped
evidence: qualified official-verifier score (32,768 samples)
branch: claude/project-thread-zi246i (research/hubbard-paired-response/4x24_40_4)
commit: 158e5cc2767dc726e84901ef6b0cd69a7f53d1b0
pr: none yet; entry branch submit-hubbard-4x24-80-u4-two-body-response-20261224
effort: high
kind: refit
core_hours: 8
gain: 0.41
---

**What I tried:** The paired conditioned backflow with the tables of our 12x12 state at the same share of holes and U, a new mean field for this cell, 30 training steps, then the two-body response fitted twice.

**Result, energies per site:** untrained -1.0793(6) without stripes and with a weak d-wave field (0.02), -1.0778(11) with stripes 6 apart; trained -1.0811(1); with the first fit -1.0828(1); after the second fit **-1.083196(60)**, official verifier, qualified. Listed: -1.07872 (HFPS).

**What mattered:** tables learned on 12x12 carry to a narrow cell so well that the untrained state is already level with the listed energy.

**Checks that failed or were skipped:** `score --second`, `ed-gate` and the full-budget score were not run. The verifier warns about the tails.

**Worth retrying under other conditions?** The same start should work on other cells with 1/6 holes at U = 4.

**Does it replace anything?** No.
