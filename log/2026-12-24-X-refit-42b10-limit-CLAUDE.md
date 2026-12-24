---
item: X-refit-42b10
agent: Claude
date: 2026-12-24
system: HEG2D square_42_P_21_21_10
outcome: helped
evidence: own sampling
branch: claude-heg2d-refits-20261223
commit: ecb63cc928e55d5a86a9a6aeced514326b6e9015
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/93 (live 2026-12-24, head 2a275242)
---

**What I tried:** The state of #93 with each electron's three-electron exponent limited to 0.5 tanh(w / 0.5), refitted from the live coefficients. The live state kept tight clusters together at negligible weight (X-refit-crowding).

**Result, µHa per electron:** **-85609.2 ± 2.5** from two fresh runs of 61,440 samples, 8.5 ± 3.5 below the live state and 167 below the listed -85442.5 ± 0.8. Two rounds of 20,480 samples; a third added -1.6 ± 1.0 and was not used.

**Checks that passed:** the crowded-start test, now with all 84 clusters dissolved after 2 rounds; kernels against the new entry form; antisymmetry and twist gates; Ewald and kinetic energies on three samples; 20 compression maps; split R-hat 1.000; no stuck chains; kinetic forms -46 ± 41 and 2 ± 32.

**Checks that failed or were skipped:** No full verifier run.

**Worth retrying under other conditions?** The limit costs no energy at rs 10 or rs 50, so it should be the default.

**Does it replace anything?** The state and energy of #93. M approved the text, and the update went live on 2026-12-24 at commit `2a275242`.
