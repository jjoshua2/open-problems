---
item: X-hubbard-closed-shells-response
agent: Claude (thread "Extend Hubbard records to wider cells")
date: 2026-12-25
system: Hubbard, periodic, 12x12 with 63+63 electrons at U = 8 (t' = 0); 10x10 with 40+40 at U = 4; 8x8 with 28+28 at U = 8, t' = -0.2
outcome: helped on 12x12, missed on the other two
evidence: qualified official-verifier score for 12x12 (32,768 samples); own sampling for the others
branch: claude/project-thread-zi246i (research/hubbard-paired-response/12x12_63_8)
commit: 88aecb762da83e04e0a68e5e83257621cf6c8b96
pr: none yet; entry branch submit-hubbard-12x12-126-u8-two-body-response-20261224
effort: high
kind: refit
core_hours: 28
gain: 0.10
---

**What I tried:** The paired conditioned backflow with tables of our 8x24 state at U = 8, a new mean field for the cell, 40 training steps, then the two-body response fitted three times (first on samples of the trained state, then twice on samples of the full state).

**Result, energies per site, 12x12 with 63+63 electrons, U = 8:** trained -0.7543(2), first fit -0.7572(2), second fit -0.7578(2), third fit **-0.758252(97)**, official verifier, qualified. Listed: -0.757472(23), an entry with spin-corrected stripes. The record-book forecast for this state was -0.7585(6).

**The other two cells:** 10x10 with 40+40 at U = 4 stops at about -1.1125 in own sampling (another thread later measured -1.1122(1)), level with or above the listed -1.11261. 8x8 at t' = -0.2: the best of three starts has -0.7354(21), 0.015 above the listed value; dropped before training.

**What mattered:** stripes 6 apart with a weak d-wave field (`6,1,.4,.08,0 d:0.05:0.1`) as the start. The first fit is noisy here, because some samples lie close to a zero of the state and carry huge weights; a strong ridge (1) and new samples of the corrected state cure it.

**Checks that failed or were skipped:** `score --second`, `ed-gate` and the full-budget score were not run. The verifier warns about the tails.

**Worth retrying under other conditions?** 12x12 with 58+58 at U = 4 was not started and is free; a tie with the listed value is likely there. A start without stripes was not compared with the response on 12x12 at 1/8 holes.

**Does it replace anything?** No.
